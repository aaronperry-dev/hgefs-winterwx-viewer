#!/usr/bin/env python3
"""Print the newest cycle with every GEFS and AIGEFS member posted:  python plan.py [--skip-if-published URL]

Writes run=YYYYMMDDHH (empty when the site already shows it) to $GITHUB_OUTPUT when that is set.
"""
import argparse
import datetime as dt
import os
import requests
import combine
import hgefs_source as H
import members as M


def posted(client, url):
    return client.get(url + ".idx", missing_ok=True) is not None


def complete(client, run, last):
    gefs = [u for m in (0, 15, 30) for u in M.gefs_urls(run, m, last)]
    return (all(posted(client, u) for u in gefs)
            and all(posted(client, M.ai_url(run, m, last, "pres")) for m in (0, 15, 30)))


def newest(client, now, last=240, lookback=6):
    run = now.astimezone(dt.timezone.utc).replace(minute=0, second=0, microsecond=0)
    run -= dt.timedelta(hours=run.hour % 6)
    for _ in range(lookback):
        if complete(client, run, last):
            return run
        run -= dt.timedelta(hours=6)
    raise SystemExit("no complete cycle found")


def published(url):
    """(run, schema) of the live site, or None."""
    try:
        r = requests.get(url.rstrip("/") + "/data/manifest.json", timeout=20, headers={"Cache-Control": "no-cache"})
        m = r.json() if r.ok else {}
        return m.get("run"), m.get("schema")
    except (requests.RequestException, ValueError):
        return None


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--skip-if-published", metavar="URL")
    args = ap.parse_args()
    run = newest(H.Client(0.6), dt.datetime.now(dt.timezone.utc))
    skip = args.skip_if_published and published(args.skip_if_published) == (run.strftime("%Y-%m-%dT%H:00:00Z"), combine.SCHEMA)
    print(f"newest complete cycle {run:%Y-%m-%d %HZ}{', already published' if skip else ''}")
    if os.environ.get("GITHUB_OUTPUT"):
        with open(os.environ["GITHUB_OUTPUT"], "a") as f:
            f.write(f"run={'' if skip else run.strftime('%Y%m%d%H')}\n")
