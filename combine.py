#!/usr/bin/env python3
"""Pool the member groups into the viewer's files:  python combine.py --parts parts --out data

data/<cycle>/fNNN.bin      ensemble-mean run totals, member categories and the mean column's fields
data/<cycle>/wHH_fNNN.bin  local probability-matched means over the HH hours (or w000: the whole run) ending at FNNN
Each is a gzip of little-endian arrays in the order given in manifest.json.
"""
from __future__ import annotations
import argparse
import datetime as dt
import gzip
import json
import logging
import multiprocessing          # workers are spawned: forking after download threads have run can deadlock
import os
import shutil
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
import hgefs_source as H
import members as M
import physics as P
import pmm
import shard as S

log = logging.getLogger("hgefs")
SCHEMA = 3
MISSING = -32768
MIN_EACH = 20                                  # members needed from each system
WINDOWS = (3, 6, 12, 24, 48, 0)                # hours; 0 = run total
MEAN_FIELDS = [("rain", "<u2", 0.0005), ("swe", "<u2", 0.0005), ("sleet", "<u2", 0.0005), ("fzra", "<u2", 0.0005),
               ("snow", "<u2", 0.01), ("stick", "<u2", 0.0005),
               ("t2m", "<i2", 0.1), ("tw2m", "<i2", 0.1), ("twmax", "<i2", 0.1), ("wbz", "<i2", 10.0), ("msl", "<i2", 0.1), ("thk", "<i2", 0.1),
               ("c_rain", "u1", 1), ("c_snow", "u1", 1), ("c_sleet", "u1", 1), ("c_fzra", "u1", 1), ("c_mixed", "u1", 1)]
PMM_FIELDS = [("precip", "<u2", 0.001), ("snow", "<u2", 0.01), ("stick", "<u2", 0.001), ("sleet", "<u2", 0.001), ("fzra", "<u2", 0.001)]


def pack(arrays, fields):
    out = []
    for name, dtype, unit in fields:
        a, info = arrays[name], np.iinfo(np.dtype(dtype))
        good = np.isfinite(a)
        v = np.rint(np.where(good, a, 0) / unit)
        if v.min() < info.min or v.max() > info.max or (dtype != "<i2" and not good.all()):
            raise ValueError(f"{name} does not fit its storage range")
        out.append((np.where(good, v, MISSING) if dtype == "<i2" else v).astype(dtype).tobytes())
    return gzip.compress(b"".join(out), 6, mtime=0)


def mean_column(state, zs):
    """Map-line fields of the ensemble-mean column."""
    n = len(M.AI_L)
    t2, msl, t, q = (state[0], state[1], state[2:2 + n], state[2 + n:])
    z = P.heights(msl, t2, t, q, M.AI_L)
    flat = lambda v: v.reshape(v.shape[0], -1) if v.ndim == 3 else v.ravel()
    c = P.column(flat(t2), flat(msl), flat(zs), flat(t), flat(z), flat(q), M.AI_L)
    F = lambda v: v.reshape(zs.shape) * 1.8 + 32
    return {"t2m": F(c["t2"]), "tw2m": F(c["tw2"]), "twmax": F(c["peak"]), "wbz": c["wbz"].reshape(zs.shape) * 3.28084,
            "msl": msl, "thk": (z[M.AI_L.index(500)] - z[0]) / 10}


def matched(args):
    """Every window and hour of one field: {(window, step): inches}."""
    field, path = args
    x = np.load(path, mmap_mode="r")          # (member, step, cells), counts per 3 hours
    n, steps, _ = x.shape
    match, out = pmm.LocalPMM(H.NY, H.NX), {}
    total = np.zeros((steps + 1, n, x.shape[2]), "f4")
    for i in range(steps):
        total[i + 1] = total[i] + x[:, i]
    unit = S.UNIT[field]
    for w in WINDOWS:
        k = w // 3
        for i in range(1, steps + 1):
            if w and i < k:
                continue          # the run total covers it
            v = total[i] if not w or i == k else total[i] - total[i - k]
            out[w, 3 * i] = np.rint(match(v) * unit / dict((f, u) for f, _, u in PMM_FIELDS)[field]).clip(0, 65535).astype("u2")
    return field, out


def combine(parts, out, workers):
    files = sorted(parts.glob("**/part_*.npz"))
    head = [np.load(f) for f in files]
    if not head or len({(str(h["run"]), int(h["steps"])) for h in head}) != 1:
        raise SystemExit("no parts, or parts from different runs")
    names = [str(m) for h in head for m in h["names"]]
    count = {s: sum(m.startswith(s) for m in names) for s in ("gefs", "ai")}
    log.info("%d members: %d GEFS, %d AIGEFS", len(names), count["gefs"], count["ai"])
    if len(set(names)) != len(names) or min(count.values()) < MIN_EACH:
        raise SystemExit(f"need at least {MIN_EACH} different members of each system")
    run, last = dt.datetime.strptime(str(head[0]["run"]), "%Y%m%d%H"), int(head[0]["steps"])
    zs, cycle, n = H.terrain(), f"{run:%Y%m%d_%H}z", len(names)
    stage = out.with_name(out.name + ".new")
    shutil.rmtree(stage, ignore_errors=True)
    (stage / cycle).mkdir(parents=True)
    # The two systems count equally even if some members are missing.
    share = {s: 0.5 / count[s] for s in count}
    def pooled(key):
        total = 0
        for h in head:
            kinds = {("gefs" if str(m).startswith("gefs") else "ai") for m in h["names"]}
            if len(kinds) != 1:
                if count["gefs"] != count["ai"]:
                    raise SystemExit("parts that mix systems need equal member counts")
            total = total + h[key] * share[kinds.pop()]
        return total
    types, cats, snow, stick, state = (pooled(k) for k in ("types", "cats", "snow", "stick", "state"))
    steps, size = list(range(3, last + 1, 3)), 0
    run_total = np.concatenate([types, snow[:, None], stick[:, None]], 1).cumsum(0, dtype="f8")
    for i, s in enumerate(steps):
        liquid = np.maximum(cats[i].sum(0), 1e-9)
        a = dict(zip(("rain", "swe", "sleet", "fzra", "snow", "stick"), run_total[i])) | mean_column(state[i].astype("f8"), zs)
        a |= {f"c_{c}": 100 * cats[i, k] / liquid for k, c in enumerate(S.CATEGORIES)}
        blob = pack(a, MEAN_FIELDS)
        (stage / cycle / f"f{s:03d}.bin").write_bytes(blob)
        size += len(blob)
    del types, cats, snow, stick, state
    tmp = stage / "tmp"
    tmp.mkdir()
    for f in S.FIELDS:
        x = np.concatenate([h[f"m_{f}"] for h in head])
        np.save(tmp / f"{f}.npy", x.reshape(n, len(steps), -1))
        del x
    fields = {}
    with ProcessPoolExecutor(workers, mp_context=multiprocessing.get_context("spawn")) as ex:
        fields = dict(ex.map(matched, [(f, tmp / f"{f}.npy") for f in S.FIELDS]))
    for key in fields["precip"]:
        blob = gzip.compress(b"".join(fields[f][key].astype("<u2").tobytes() for f, _, _ in PMM_FIELDS), 6, mtime=0)
        (stage / cycle / f"w{key[0]:03d}_f{key[1]:03d}.bin").write_bytes(blob)
        size += len(blob)
    shutil.rmtree(tmp)
    gefs_steps = min(({int(v) for v in h["gefs_steps"]} for h in head if len(h["gefs_steps"])), key=len, default=set())
    built = dt.datetime.now(dt.timezone.utc)
    manifest = {"schema": SCHEMA, "run": run.strftime("%Y-%m-%dT%H:00:00Z"), "built": built.strftime("%Y-%m-%dT%H:%M:%SZ"),
                "version": built.strftime("%Y%m%d%H%M%S"), "cycle": cycle, "members": count, "steps": steps, "windows": list(WINDOWS),
                "gefs_complete": set(range(0, last + 1, 3)) <= gefs_steps, "wet_in": round(P.WET_3H_MM / 25.4, 4), "missing": MISSING,
                "fields": MEAN_FIELDS, "pmm_fields": PMM_FIELDS,
                "grid": {"nx": H.NX, "ny": H.NY, "lon_min": float(H.LONS[0]), "lon_max": float(H.LONS[-1]),
                         "lat_min": float(H.LATS[-1]), "lat_max": float(H.LATS[0]), "dx": H.DX, "dy": H.DX}}
    (stage / "manifest.json").write_text(json.dumps(manifest))
    shutil.rmtree(out, ignore_errors=True)
    stage.rename(out)
    log.info("%s: %d hours, %.1f MB", cycle, len(steps), size / 1e6)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--parts", type=Path, default="parts")
    ap.add_argument("--out", type=Path, default="data")
    ap.add_argument("--workers", type=int, default=os.cpu_count())
    a = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    combine(a.parts, a.out, a.workers)
