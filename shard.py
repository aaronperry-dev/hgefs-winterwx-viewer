#!/usr/bin/env python3
"""Type and total one group of HGEFS members:  python shard.py --run 2026122306 --part 0/8 --out parts

Writes parts/part_<i>.npz: each member's 3-hour liquid, snowfall, accumulating snow water, sleet and freezing rain (for the
probability-matched means), plus sums over the group that combine.py adds up (amounts by type, liquid by member category,
mean columns). Groups are independent, so they run as parallel jobs. --part gefs:0/3 or ai:1/11 splits one system.
"""
from __future__ import annotations
import argparse
import datetime as dt
import logging
import multiprocessing          # workers are spawned: forking after download threads have run can deadlock
import os
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path
import numpy as np
import hgefs_source as H
import members as M
import physics as P

log = logging.getLogger("hgefs")
FIELDS = ("precip", "snow", "stick", "sleet", "fzra")
UNIT = {"precip": 0.0005, "snow": 0.005, "stick": 0.0005, "sleet": 0.0005, "fzra": 0.0005}      # inches per count
CATEGORIES = ("rain", "snow", "sleet", "fzra", "mixed")
MIXED_SHARE = 0.0999          # a member's step is mixed when a second type has at least 10 % of its liquid
IN = 1 / 25.4


def gefs_member(client, run, m, last):
    steps = range(0, last + 1, 3)
    with ThreadPoolExecutor(8) as ex:
        got = dict(zip(steps, ex.map(lambda s: M.gefs_step(client, run, m, s), steps)))
    liquid = {s: got[s][1] if s % 6 else np.maximum(got[s][1] - got[s - 3][1], 0) for s in steps if s}
    return {s: got[s][0] for s in steps}, liquid, M.GEFS_L


def ai_member(client, run, m, last, gefs):
    """AIGEFS is 6-hourly; the 3-hourly GEFS mean shapes the in-between hours (see physics.midpoint)."""
    steps = range(0, last + 1, 6)
    with ThreadPoolExecutor(3) as ex:
        got = dict(zip(steps, ex.map(lambda s: M.ai_step(client, run, m, s), steps)))
    col, liquid = {0: got[0][0]}, {}
    for b in steps[1:]:
        col[b] = got[b][0]
        ok = all(s in gefs for s in (b - 6, b - 3, b))
        mid = P.midpoint(col[b - 6], col[b], {"a": gefs[b - 6], "m": gefs[b - 3], "b": gefs[b]} if ok else None, M.AI_L)
        mid["z"] = P.heights(mid["msl"], mid["t2"], mid["t"], mid["q"], M.AI_L)
        col[b - 3] = mid
        split = {"tp1": gefs[b - 3]["tp3"], "tp6": gefs[b - 3]["tp3"] + gefs[b]["tp3"]} if ok else None
        liquid[b - 3], liquid[b] = P.three_hour_split(got[b][1], split)
    return col, liquid, M.AI_L


def member(args):
    """All products of one member, or None when its files cannot be read."""
    name, run, last, gefs, gap = args
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    t0 = time.time()
    try:
        if name.startswith("gefs"):
            col, liquid, levels = gefs_member(H.Client(0.0, retries=4), run, int(name[4:]), last)
        else:
            col, liquid, levels = ai_member(H.Client(gap), run, int(name[2:]), last, gefs)
    except Exception as exc:
        log.warning("%s left out: %s", name, exc)
        return name, None
    t1, zs, n = time.time(), H.terrain(), last // 3
    keep = [levels.index(p) for p in M.AI_L]
    out = {f: np.zeros((n,) + zs.shape, "u2") for f in FIELDS}
    types, cats = np.zeros((n, 4) + zs.shape, "f4"), np.zeros((n, 5) + zs.shape, "f4")
    snow, stick = np.zeros((n,) + zs.shape, "f4"), np.zeros((n,) + zs.shape, "f4")
    state = np.zeros((n, 2 + 2 * len(keep)) + zs.shape, "f4")
    dry = np.zeros(zs.shape)
    for s in range(3, last + 1, 3):
        i, r = s // 3 - 1, P.three_hour_step(col[s - 3], col[s], liquid[s], zs, levels, liquid.get(s - 3, dry), liquid.get(s + 3, dry))
        a = r["amounts"] * IN
        total = a.sum(0)
        if np.abs(total - liquid[s] * IN).max() > 1e-6:
            raise ValueError(f"{name} F{s:03d}: types do not add up to the liquid")
        for f, v in zip(FIELDS, (total, r["snow"] * IN, r["stick"] * IN, a[P.SLEET], a[P.FZRA])):
            out[f][i] = np.minimum(np.rint(v / UNIT[f]), 65535)
        types[i], snow[i], stick[i] = a, r["snow"] * IN, r["stick"] * IN
        order = np.sort(a, axis=0)
        cat = np.where(order[-2] >= MIXED_SHARE * total, 4, a.argmax(0))
        for k in range(5):
            cats[i, k] = np.where(cat == k, total, 0)
        c = col[s]
        state[i] = np.concatenate([c["t2"][None], c["msl"][None], c["t"][keep], c["q"][keep]])
    log.info("%s: read %.0f s, typed %.0f s", name, t1 - t0, time.time() - t1)
    return name, (out, types, cats, snow, stick, state)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", required=True, help="YYYYMMDDHH")
    ap.add_argument("--part", default="0/1")
    ap.add_argument("--steps", type=int, default=240)
    ap.add_argument("--out", type=Path, default="parts")
    ap.add_argument("--workers", type=int, default=os.cpu_count())
    args = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    run = dt.datetime.strptime(args.run, "%Y%m%d%H").replace(tzinfo=dt.timezone.utc)
    system, _, part = args.part.rpartition(":")
    i, n = (int(v) for v in part.split("/"))
    names = [m for m in M.MEMBERS if m.startswith(system)][i::n]
    gefs = H.read_gefs(run, args.steps) if any(m.startswith("ai") for m in names) else {}
    workers = min(args.workers, len(names))
    sums, each, got = None, {f: [] for f in FIELDS}, []
    with ProcessPoolExecutor(workers, mp_context=multiprocessing.get_context("spawn")) as ex:          # NOMADS spacing is shared by the workers: 100 requests a minute in all
        for name, r in ex.map(member, [(m, run, args.steps, gefs, 0.6 * workers) for m in names]):
            if r is None:
                continue
            got.append(name)
            for f in FIELDS:
                each[f].append(r[0][f])
            sums = list(r[1:]) if sums is None else [a + b for a, b in zip(sums, r[1:])]
    if not got:
        raise SystemExit("no member of this group could be read")
    args.out.mkdir(parents=True, exist_ok=True)
    tag = f"{system or 'all'}_{i}"
    np.savez_compressed(args.out / f"part_{tag}.npz", names=np.array(got), run=args.run, steps=args.steps, gefs_steps=np.array(sorted(gefs)),
                        **{f"m_{f}": np.stack(v) for f, v in each.items()}, **dict(zip(("types", "cats", "snow", "stick", "state"), sums)))
    log.info("part %s: %d of %d members", args.part, len(got), len(names))


if __name__ == "__main__":
    main()
