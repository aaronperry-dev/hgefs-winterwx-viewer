"""Readers for the 62 HGEFS members: 31 GEFS (0.5 deg, 3-hourly, AWS) and 31 AIGEFS (0.25 deg, 6-hourly, NOMADS).

HGEFS is the pool of these two ensembles. NOAA posts only its mean and spread, so the members are read from their own
feeds. The AIGEFS copies on AWS (EAGLE_ensemble) are NOT used: checked 22 Dec 2026, they are a different version of the
model (about 4 mb apart by F120 from the same start), while the NOMADS members average to NOAA's HGEFS mean. A column is {t2 (degC), msl (mb), w850 (Pa/s), e2 (2-m vapor pressure, mb; GEFS only), t (degC), q (kg/kg), z (m)}.
"""
from __future__ import annotations
import logging
import numpy as np
import hgefs_source as H
import physics as P

log = logging.getLogger("hgefs")
AIGEFS = "https://nomads.ncep.noaa.gov/pub/data/nccf/com/aigefs/prod"
LEVELS_A = (1000, 925, 850, 700, 500)                 # pgrb2a
LEVELS_B = (950, 900, 800, 750, 600, 400, 300)        # pgrb2b
GEFS_L = tuple(sorted(LEVELS_A + LEVELS_B, reverse=True))
AI_L = H.LEVELS
MEMBERS = [f"gefs{m:02d}" for m in range(31)] + [f"ai{m:02d}" for m in range(31)]


def gefs_urls(run, m, step):
    name = "gec00" if m == 0 else f"gep{m:02d}"
    base = f"{H.GEFS_AWS}/gefs.{run:%Y%m%d}/{run:%H}/atmos"
    return [f"{base}/pgrb2{x}p5/{name}.t{run:%H}z.pgrb2{x}.0p50.f{step:03d}" for x in "ab"]


def ai_url(run, m, step, kind):
    return f"{AIGEFS}/aigefs.{run:%Y%m%d}/{run:%H}/mem{m:03d}/model/atmos/grib2/aigefs.t{run:%H}z.{kind}.f{step:03d}.grib2"


def gefs_step(client, run, m, step):
    """(column, liquid since the last multiple of 6 h in mm) of one GEFS member."""
    ua, ub = gefs_urls(run, m, step)
    pair = lambda levels: {(v, f"{p} mb", None): k + str(p) for v, k in (("TMP", "t"), ("RH", "r")) for p in levels}
    want = {("TMP", "2 m above ground", None): "t2", ("RH", "2 m above ground", None): "r2",
            ("PRMSL", "mean sea level", None): "msl", ("VVEL", "850 mb", None): "w850"} | pair(LEVELS_A)
    if step:
        want[("APCP", "surface", f"{(step - 1) // 6 * 6}-{step} hour acc fcst")] = "tp"
    f = H.fetch_fields(client, ua, want) | H.fetch_fields(client, ub, pair(LEVELS_B))
    t = np.stack([f[f"t{p}"] - 273.15 for p in GEFS_L])
    q = np.stack([H.saturation_q(t[k], f[f"r{p}"], p) for k, p in enumerate(GEFS_L)])
    t2 = f["t2"] - 273.15
    c = {"t2": t2, "msl": f["msl"] / 100, "w850": f["w850"], "t": t, "q": q, "e2": np.clip(f["r2"], 1, 100) / 100 * P.es_water(t2)}
    return finish(c, GEFS_L, f.get("tp"), step)


def ai_step(client, run, m, step):
    """(column, 6-hour liquid in mm) of one AIGEFS member."""
    want = {("TMP", "2 m above ground", None): "t2", ("PRMSL", "mean sea level", None): "msl"}
    if step:
        want[("APCP", "surface", f"{step - 6}-{step} hour acc fcst")] = "tp"
    f = H.fetch_fields(client, ai_url(run, m, step, "sfc"), want)
    f |= H.fetch_fields(client, ai_url(run, m, step, "pres"),
                        {(v, f"{p} mb", None): k + str(p) for v, k in (("TMP", "t"), ("SPFH", "q")) for p in AI_L}
                        | {("VVEL", "850 mb", None): "w850"})
    c = {"t2": f["t2"] - 273.15, "msl": f["msl"] / 100, "w850": f["w850"], "t": np.stack([f[f"t{p}"] - 273.15 for p in AI_L]),
         "q": np.maximum(np.stack([f[f"q{p}"] for p in AI_L]), 0)}
    return finish(c, AI_L, f.get("tp"), step)


def finish(c, levels, tp, step):
    c["z"] = P.heights(c["msl"], c["t2"], c["t"], c["q"], levels)
    tp = None if tp is None else np.maximum(tp, 0)
    H.check(dict(c, **({} if tp is None else {"tp": tp})), step)
    return c, tp
