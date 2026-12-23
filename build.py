#!/usr/bin/env python3
"""Fetch the newest complete HGEFS cycle and write the viewer's 3-hourly frames.

python build.py [--out data] [--skip-if-published URL] [--steps 240]

Each frame data/<cycle>/fNNN.bin is a gzip of little-endian arrays, in the order listed in manifest.json "fields":
uint16 run totals since F000 (so any window is the difference of two frames), then int16 values at the frame's time,
then uint8 codes. Everything is in display units.
"""
from __future__ import annotations
import argparse
import datetime as dt
import gzip
import json
import logging
import shutil
import sys
import time
from pathlib import Path
import numpy as np
import requests
import hgefs_source as H
import physics as P

SCHEMA = 1
IN = 1 / 25.4
MISSING = -32768
# name: (dtype, size of one count)
FIELDS = [("rain", "<u2", 0.0005), ("swe", "<u2", 0.0005), ("sleet", "<u2", 0.0005), ("fzra", "<u2", 0.0005),   # in, liquid
          ("snow", "<u2", 0.01),                      # in, snowfall with the Kuchera ratio
          ("stick", "<u2", 0.0005),                   # in, snow water that accumulates (times 10, 12, 13 for fixed ratios)
          ("t2m", "<i2", 0.1), ("tw2m", "<i2", 0.1), ("twmax", "<i2", 0.1),      # degF
          ("wbz", "<i2", 10.0), ("msl", "<i2", 0.1), ("thk", "<i2", 0.1),        # ft above ground, mb, dam
          ("first", "u1", 1), ("last", "u1", 1)]      # leading type in the step's first and last 18 minutes (0 = dry)
log = logging.getLogger("hgefs")


def pack(arrays):
    out = []
    for name, dtype, unit in FIELDS:
        a = arrays[name]
        if dtype == "u1":
            out.append(a.astype("u1").tobytes())
            continue
        lo, hi = (0, 65535) if dtype == "<u2" else (-32767, 32767)
        v = np.rint(np.where(np.isfinite(a), a, 0) / unit)
        if v.min() < lo or v.max() > hi:
            raise ValueError(f"{name} does not fit its storage range: {a.min()} to {a.max()}")
        if dtype == "<i2":
            v = np.where(np.isfinite(a), v, MISSING)
        elif not np.isfinite(a).all():
            raise ValueError(f"{name} has missing values")
        out.append(v.astype(dtype).tobytes())
    return gzip.compress(b"".join(out), 6, mtime=0)


def instant(f, zs):
    """Whole-grid values at a frame's valid time."""
    flat = lambda x: x.reshape(x.shape[0], -1) if x.ndim == 3 else x.ravel()
    c = P.column(flat(f["t2"]), flat(f["msl"]), flat(zs), flat(f["t"]), flat(f["z"]), flat(f["q"]), H.LEVELS)
    F = lambda x: x.reshape(zs.shape) * 1.8 + 32
    k5, k10 = H.LEVELS.index(500), H.LEVELS.index(1000)
    return {"t2m": F(c["t2"]), "tw2m": F(c["tw2"]), "twmax": F(c["peak"]), "wbz": c["wbz"].reshape(zs.shape) * 3.28084,
            "msl": f["msl"], "thk": (f["z"][k5] - f["z"][k10]) / 10}


def frames(read, timing, last, zs):
    """Yield (step, arrays, info) every 3 hours. read(step) returns a native 6-hourly HGEFS time."""
    total = {k: np.zeros(zs.shape) for k in ("rain", "swe", "sleet", "fzra", "snow", "stick")}
    a = read(0)
    for end in range(6, last + 1, 6):
        b, t = read(end), timing.get(end)
        for half, liquid in enumerate(P.three_hour_split(b["tp"], t)):
            r = P.three_hour_step(a, b, half, liquid, zs, H.LEVELS, t)
            err = np.abs(r["amounts"].sum(0) - liquid).max()
            if err > 1e-6:
                raise ValueError(f"types do not add up to the total precipitation (off by {err:.2g} mm)")
            for k, v in zip(("rain", "swe", "sleet", "fzra", "snow", "stick"), (*r["amounts"], r["snow"], r["stick"])):
                total[k] += v * IN
            wet = liquid >= P.WET_3H_MM
            out = dict(total, **instant(P.mix(a, b, (half + 1) / 2, t), zs),
                       first=np.where(wet, r["first"] + 1, 0), last=np.where(wet, r["last"] + 1, 0))
            yield end - 3 + 3 * half, out, {"native": half == 1, "gefs_timing": t is not None}
        a = b


def published(url):
    """(run, schema) of the live site, or None."""
    try:
        m = requests.get(url.rstrip("/") + "/data/manifest.json", timeout=20, headers={"Cache-Control": "no-cache"})
        m = m.json() if m.ok else {}
        return m.get("run"), m.get("schema")
    except (requests.RequestException, ValueError):
        return None


def build(run, read, timing, out, last=240):
    zs = H.terrain()
    cycle = f"{run:%Y%m%d_%H}z"
    stage = out.with_name(out.name + ".new")
    shutil.rmtree(stage, ignore_errors=True)
    (stage / cycle).mkdir(parents=True)
    steps, native, timed, size = [], [], [], 0
    for step, arrays, info in frames(read, timing, last, zs):
        blob = pack(arrays)
        (stage / cycle / f"f{step:03d}.bin").write_bytes(blob)
        steps.append(step); size += len(blob)
        if info["native"]: native.append(step)
        if info["gefs_timing"]: timed.append(step)
        log.info("F%03d  %.0f KB  max run-total snow %.1f in, liquid %.2f in", step, len(blob) / 1e3, arrays["snow"].max(),
                 max((arrays["rain"] + arrays["swe"] + arrays["sleet"] + arrays["fzra"]).max(), 0))
    built = dt.datetime.now(dt.timezone.utc)
    manifest = {"schema": SCHEMA, "model": "HGEFS ensemble mean (62 members)", "run": run.strftime("%Y-%m-%dT%H:00:00Z"),
                "built": built.strftime("%Y-%m-%dT%H:%M:%SZ"), "version": built.strftime("%Y%m%d%H%M%S"), "cycle": cycle,
                "steps": steps, "native_steps": native, "gefs_timed_steps": timed, "substeps": P.SUBSTEPS,
                "wet_in": round(P.WET_3H_MM * IN, 4), "missing": MISSING, "fields": [list(f) for f in FIELDS],
                "grid": {"nx": H.NX, "ny": H.NY, "lon_min": float(H.LONS[0]), "lon_max": float(H.LONS[-1]),
                         "lat_min": float(H.LATS[-1]), "lat_max": float(H.LATS[0]), "dx": H.DX, "dy": H.DX}}
    (stage / "manifest.json").write_text(json.dumps(manifest))
    shutil.rmtree(out, ignore_errors=True)
    stage.rename(out)
    log.info("%s: %d frames, %.1f MB", cycle, len(steps), size / 1e6)
    return manifest


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default="data", type=Path)
    ap.add_argument("--steps", default=240, type=int, help="last forecast hour (a multiple of 6)")
    ap.add_argument("--skip-if-published", metavar="URL", help="exit with code 3 when this site already shows the newest cycle")
    args = ap.parse_args()
    if args.steps % 6 or not 6 <= args.steps <= 240:
        ap.error("--steps must be a multiple of 6 from 6 to 240")
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    client = H.Client()
    run = H.latest_run(client, dt.datetime.now(dt.timezone.utc), args.steps)
    log.info("newest complete HGEFS cycle: %s", run.strftime("%Y-%m-%d %HZ"))
    if args.skip_if_published and published(args.skip_if_published) == (run.strftime("%Y-%m-%dT%H:00:00Z"), SCHEMA):
        log.info("already published")
        sys.exit(3)
    t0 = time.time()
    timing = H.read_gefs_timing(run, list(range(6, args.steps + 1, 6)))
    if len(timing) < args.steps // 6:
        log.warning("GEFS timing missing for %d six-hour blocks; those are split evenly", args.steps // 6 - len(timing))
    build(run, lambda s: H.read_step(client, run, s), timing, args.out, args.steps)
    log.info("%d NOMADS requests, %.0f MB, %.0f s", client.requests, client.bytes / 1e6, time.time() - t0)


if __name__ == "__main__":
    main()
