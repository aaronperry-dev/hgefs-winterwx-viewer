"""Readers for the HGEFS ensemble mean (NOMADS) and the 3-hourly GEFS ensemble mean (AWS).

HGEFS  hgefs/prod/hgefs.YYYYMMDD/HH/ensstat/products/atmos/grib2/hgefs.tHHz.{sfc,pres}.avg.fFFF.grib2
       0.25 deg, 62-member mean, F000-F240 every SIX hours (no 3-hour files exist), byte ranges from the .idx files.
       sfc: 2-m TMP, PRMSL, APCP (6-hour bucket). pres: HGT, TMP, SPFH, VVEL on 13 levels (1000-300 mb used here).
GEFS   gefs.YYYYMMDD/HH/atmos/pgrb2ap5/geavg.tHHz.pgrb2a.0p50.fFFF, 0.5 deg, 3-hourly, 31-member mean (half of HGEFS): precipitation,
       2-m, pressure-level T and RH, 850-mb VVEL, and the share of members with each precipitation type.
"""
from __future__ import annotations
import datetime as dt
import logging
import random
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
import requests

log = logging.getLogger("hgefs")
NOMADS = "https://nomads.ncep.noaa.gov/pub/data/nccf/com/hgefs/prod"
GEFS_AWS = "https://noaa-gefs-pds.s3.amazonaws.com"
UA = "hgefs-winterwx-viewer/1.0 (+https://github.com/aaronperry-dev; polite sequential range client)"
GEFS_LEVELS = (1000, 925, 850, 700, 500)
LEVELS = (1000, 925, 850, 700, 600, 500, 400, 300)
DOMAIN = {"lon_min": -127.0, "lon_max": -58.0, "lat_min": 23.0, "lat_max": 53.0}
DX = 0.25
NX, NY = 277, 121
LONS = DOMAIN["lon_min"] + DX * np.arange(NX)
LATS = DOMAIN["lat_max"] - DX * np.arange(NY)          # north to south
TERRAIN = Path(__file__).with_name("terrain_0p25.bin")


class Client:
    """GET with a minimum spacing between requests and retries. NCEP blocks IPs above 120 hits a minute; the default
    0.7 s spacing stays under 86."""

    def __init__(self, min_interval=0.7, retries=5, timeout=60):
        self.gap, self.retries, self.timeout = min_interval, retries, timeout
        self.lock, self.last, self.requests, self.bytes = threading.Lock(), 0.0, 0, 0
        self.s = requests.Session()
        self.s.headers.update({"User-Agent": UA, "Accept-Encoding": "identity"})

    def get(self, url, rng=None, missing_ok=False):
        headers = {"Range": f"bytes={rng[0]}-{'' if rng[1] is None else rng[1]}"} if rng else {}
        for attempt in range(self.retries + 1):
            with self.lock:
                wait = self.last + self.gap - time.monotonic()
                if wait > 0:
                    time.sleep(wait)
                self.last = time.monotonic()
                self.requests += 1
            try:
                r = self.s.get(url, headers=headers, timeout=self.timeout)
            except requests.RequestException as exc:
                err = str(exc)
            else:
                if r.status_code == (206 if rng else 200):
                    if not rng or rng[1] is None or len(r.content) == rng[1] - rng[0] + 1:
                        self.bytes += len(r.content)
                        return r.content
                    err = "short range read"
                elif r.status_code in (403, 404) and missing_ok:
                    return None
                elif r.status_code in (403, 429, 500, 502, 503, 504):
                    err = f"HTTP {r.status_code}"
                else:
                    raise RuntimeError(f"HTTP {r.status_code} for {url}")
            if attempt == self.retries:
                raise RuntimeError(f"{err} after {attempt + 1} tries: {url}")
            pause = min(60, 2 * 2 ** attempt + random.random())
            log.warning("%s; retrying in %.0f s", err, pause)
            time.sleep(pause)


def parse_idx(text):
    rows = []
    for line in text.strip().splitlines():
        p = line.split(":")
        if len(p) >= 6:
            rows.append({"var": p[3], "level": p[4], "fcst": p[5], "off": int(p[1]), "end": None})
    for a, b in zip(rows, rows[1:]):
        a["end"] = b["off"] - 1
    return rows


def split_messages(blob):
    """GRIB2 messages in a byte string (total length is octets 9-16 of section 0)."""
    out, i = [], 0
    while i < len(blob):
        if blob[i:i + 4] != b"GRIB":
            raise ValueError("byte range does not start on a GRIB message")
        n = int.from_bytes(blob[i + 8:i + 16], "big")
        out.append(blob[i:i + n])
        i += n
    return out


def decode(msg):
    """Global regular lat/lon message -> (north-to-south, 0-360 east array, dx)."""
    import eccodes as ec
    h = ec.codes_new_from_message(msg)
    try:
        if ec.codes_get(h, "gridType") != "regular_ll" or ec.codes_get(h, "scanningMode") != 0:
            raise ValueError("unexpected GRIB grid")
        ni, nj = ec.codes_get(h, "Ni"), ec.codes_get(h, "Nj")
        if ec.codes_get(h, "latitudeOfFirstGridPointInDegrees") != 90 or ec.codes_get(h, "longitudeOfFirstGridPointInDegrees") != 0:
            raise ValueError("unexpected GRIB origin")
        return ec.codes_get_values(h).reshape(nj, ni), 360.0 / ni
    finally:
        ec.codes_release(h)


def crop(msg):
    """Decode and cut the forecast domain; 0.5 deg fields are interpolated bilinearly to the 0.25 deg points."""
    a, dx = decode(msg)
    if dx == DX:
        r0, c0 = round((90 - DOMAIN["lat_max"]) / dx), round((DOMAIN["lon_min"] + 360) / dx)
        out = a[r0:r0 + NY, c0:c0 + NX]
    else:
        fy, fx = (90 - LATS) / dx, (LONS + 360) / dx
        y0, x0 = np.floor(fy).astype(int), np.floor(fx).astype(int)
        ty, tx = (fy - y0)[:, None], (fx - x0)[None, :]
        y1, x1 = y0 + 1, x0 + 1
        out = ((a[np.ix_(y0, x0)] * (1 - tx) + a[np.ix_(y0, x1)] * tx) * (1 - ty)
               + (a[np.ix_(y1, x0)] * (1 - tx) + a[np.ix_(y1, x1)] * tx) * ty)
    if not np.isfinite(out).all():
        raise ValueError("missing values in a GRIB field")
    return out.astype(float)


def fetch_fields(client, url, want):
    """want: {(var, level, fcst or None): key}. Adjacent messages are read in one range request."""
    rows = parse_idx(client.get(url + ".idx").decode())
    picked = []
    for (var, level, fcst), key in want.items():
        hit = [r for r in rows if r["var"] == var and r["level"] == level and (fcst is None or r["fcst"] == fcst)]
        if len(hit) != 1:
            raise RuntimeError(f"{var} {level} {fcst or ''}: {len(hit)} matches in {url}.idx")
        picked.append((hit[0], key))
    picked.sort(key=lambda p: p[0]["off"])
    groups = []
    for row, key in picked:
        if groups and groups[-1][-1][0]["end"] == row["off"] - 1:
            groups[-1].append((row, key))
        else:
            groups.append([(row, key)])
    out = {}
    for g in groups:
        msgs = split_messages(client.get(url, (g[0][0]["off"], g[-1][0]["end"])))
        if len(msgs) != len(g):
            raise RuntimeError(f"expected {len(g)} messages, got {len(msgs)}: {url}")
        for m, (_, key) in zip(msgs, g):
            out[key] = crop(m)
    return out


def hgefs_url(run, step, kind):
    return f"{NOMADS}/hgefs.{run:%Y%m%d}/{run:%H}/ensstat/products/atmos/grib2/hgefs.t{run:%H}z.{kind}.avg.f{step:03d}.grib2"


def latest_run(client, now, last_step=240, lookback=6):
    """Newest cycle whose last surface and pressure files are both posted."""
    run = now.astimezone(dt.timezone.utc).replace(minute=0, second=0, microsecond=0)
    run -= dt.timedelta(hours=run.hour % 6)
    for _ in range(lookback):
        if all(client.get(hgefs_url(run, last_step, k) + ".idx", missing_ok=True) for k in ("sfc", "pres")):
            return run
        run -= dt.timedelta(hours=6)
    raise RuntimeError("no complete HGEFS cycle on NOMADS")


def read_step(client, run, step):
    """One native HGEFS time in degC, m, kg/kg, mb and mm: t2, msl, w850 (Pa/s), tp (6-hour, absent at F000),
    t/z/q by level."""
    want = {("TMP", "2 m above ground", None): "t2", ("PRMSL", "mean sea level", None): "msl"}
    if step:
        want[("APCP", "surface", f"{step - 6}-{step} hour acc fcst")] = "tp"
    f = fetch_fields(client, hgefs_url(run, step, "sfc"), want)
    pl = fetch_fields(client, hgefs_url(run, step, "pres"),
                      {(v, f"{p} mb", None): k + str(p) for v, k in (("TMP", "t"), ("HGT", "z"), ("SPFH", "q")) for p in LEVELS}
                      | {("VVEL", "850 mb", None): "w850"})
    out = {"t2": f["t2"] - 273.15, "msl": f["msl"] / 100, "w850": pl["w850"],
           "t": np.stack([pl[f"t{p}"] - 273.15 for p in LEVELS]), "z": np.stack([pl[f"z{p}"] for p in LEVELS]),
           "q": np.maximum(np.stack([pl[f"q{p}"] for p in LEVELS]), 0)}
    if step:
        out["tp"] = np.maximum(f["tp"], 0)
    check(out, step)
    return out


def check(f, step):
    """Refuse mis-decoded or mislabeled data rather than mapping it."""
    for name, a, lo, hi in (("2-m temperature", f["t2"], -70, 60), ("sea-level pressure", f["msl"], 900, 1080),
                            ("temperature aloft", f["t"], -95, 50), ("humidity", f["q"], 0, 0.04), ("850-mb vertical velocity", f["w850"], -20, 20),
                            ("6-hour precipitation", f.get("tp", np.zeros(1)), 0, 500)):
        if a.min() < lo or a.max() > hi:
            raise ValueError(f"F{step:03d} {name} out of range: {a.min():.3g} to {a.max():.3g}")
    if (np.diff(f["z"], axis=0) <= 0).any():
        raise ValueError(f"F{step:03d} heights do not increase upward")


def saturation_q(t, rh, p):
    """Specific humidity from temperature (degC) and relative humidity over water (%) at p mb."""
    e = np.clip(rh, 0, 100) / 100 * 6.1094 * np.exp(17.625 * t / (243.04 + t))
    return 0.62198 * e / (p - 0.37802 * e)


def read_gefs(run, last, workers=8):
    """GEFS-mean columns every 3 hours, {step: {t2, msl, w850, t, q (GEFS_LEVELS), tp3, flags}}: tp3 is the step's own
    3-hour liquid (mm) and flags the share of members with (rain, snow, sleet, freezing rain) in it. Hours that cannot be
    read are left out; the pipeline then falls back to straight lines and an even split there, and says so."""
    client = Client(min_interval=0.02, retries=3, timeout=30)
    types = ("CRAIN", "CSNOW", "CICEP", "CFRZR")

    def one(step):
        url = f"{GEFS_AWS}/gefs.{run:%Y%m%d}/{run:%H}/atmos/pgrb2ap5/geavg.t{run:%H}z.pgrb2a.0p50.f{step:03d}"
        want = {("TMP", "2 m above ground", None): "t2", ("PRMSL", "mean sea level", None): "msl", ("VVEL", "850 mb", None): "w850"}
        want |= {(v, f"{p} mb", None): k + str(p) for v, k in (("TMP", "t"), ("RH", "r")) for p in GEFS_LEVELS}
        if step:
            start = (step - 1) // 6 * 6
            want[("APCP", "surface", f"{start}-{step} hour acc fcst")] = "tp"
            want |= {(v, "surface", f"{start}-{step} hour ave fcst"): v for v in types}
        try:
            f = fetch_fields(client, url, want)
        except Exception as exc:
            log.warning("GEFS F%03d unavailable: %s", step, exc)
            return step, None
        t = np.stack([f[f"t{p}"] - 273.15 for p in GEFS_LEVELS])
        out = {"t2": f["t2"] - 273.15, "msl": f["msl"] / 100, "w850": f["w850"], "t": t,
               "q": np.stack([saturation_q(t[k], f[f"r{p}"], p) for k, p in enumerate(GEFS_LEVELS)])}
        if step:
            out["tp"], out["fl"] = np.maximum(f["tp"], 0), np.clip(np.stack([f[v] for v in types]), 0, 1)
        return step, out

    with ThreadPoolExecutor(workers) as ex:
        got = {s: v for s, v in ex.map(one, range(0, last + 1, 3)) if v}
    for s, v in got.items():          # hours divisible by 6 carry 6-hour values: take the first 3 hours out
        if s % 6 == 3:
            v["tp3"], v["flags"] = v["tp"], v["fl"]
        elif s and s - 3 in got:
            first = got[s - 3]
            v["tp3"], v["flags"] = np.maximum(v["tp"] - first["tp"], 0), np.clip(2 * v["fl"] - first["fl"], 0, 1)
    return got


def terrain():
    z = np.fromfile(TERRAIN, dtype="<f4").astype(float)
    if z.size != NX * NY:
        raise ValueError("terrain_0p25.bin does not match the domain grid")
    return z.reshape(NY, NX)
