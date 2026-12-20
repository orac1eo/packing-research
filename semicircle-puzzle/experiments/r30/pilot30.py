"""Compare the integer and continuous schedules at equal search settings."""

import argparse
import time
from collections import Counter
from pathlib import Path

import numpy as np
from _ledger import now_utc
from angles import separated
from conflicts import BASE, BEST, TARGET, read, write_report
from extend import CONTROL, PACKED
from geometric import check_angles
from pilot import THREAD_ENV, begin, checkpoint, verify
from pose import FREE
from rank30 import ALTERNATE, BANK, OUT, SETTINGS, Extension
from search import INITIAL

from semipack.geometry import min_enclosing_circle
from semipack.io import sha256_file, write_candidate
from semipack.official import score_file

# Same first arm and continuous control. Other arms explore depth or displacement.
CONFIG = {
    3001: (SETTINGS, 0.078, 2),
    3011: (SETTINGS, 0.078, 2),
    3002: (SETTINGS, 0.094, 1),
    3003: (((140, -70), 400, 0.0077, 800), 0.082, 2),
    3004: (((790, -120), 405, 0.0074, 800), 0.079, 2),
}
LIMIT = 220000


def cases(model, anchor, target, radius, branches):
    base, steps, T, z, G, room = model.setup(anchor, target, 2, 850)
    for i in branches:
        hits, n = separated(T, z[i], G, room[i], radius, LIMIT, PACKED)
        rows = np.tile(base, (len(hits), 1, 1))
        if len(hits):
            rows.reshape(len(hits), 45)[:, FREE] += hits[:, :31] @ model.transform.T @ model.lift.T
            rows[:, 3, 2] += steps[i]
        yield int(i), n, rows / 1e6


def sources():
    return [
        BASE,
        INITIAL,
        BANK,
        ALTERNATE,
        PACKED,
        *[
            Path("experiments") / p
            for p in (
                "r27/angles.py",
                "r28/extend.py",
                "r30/rank30.py",
                "r30/pilot30.py",
                "r24/geometric.py",
            )
        ],
    ]


def control(out):
    out.mkdir()
    write_report(
        out / "manifest.json",
        {
            "created_utc": now_utc(),
            "seed": "deterministic",
            "budget_cpu_s": 90,
            "shared": "C controls",
            "hypothesis": "Recover the known grid before comparing rankings",
            "settings": CONFIG,
            "inputs": {str(f): sha256_file(f) for f in sources()},
        },
    )
    start, cpu = time.monotonic(), time.process_time()
    anchor = np.load(BANK, mmap_mode="r")[CONTROL]
    expected = read(BASE)
    checks = []
    for seed, (settings, radius, width) in CONFIG.items():
        g = Extension(*settings)
        result = list(cases(g, anchor, BEST + 1e-9, radius, [0, 1]))
        item = {
            "seed": seed,
            "matches": [b for b, n, q in result if any(np.array_equal(x, expected) for x in q)],
            "nodes": [n for b, n, q in result],
            "leaves": [len(q) for b, n, q in result],
        }
        checks.append(item)
        print(item, flush=True)
    write_report(
        out / "result.json",
        {"cases": checks, "cpu_s": time.process_time() - cpu, "wall_s": time.monotonic() - start},
    )


def schedule(pool, rank, block):
    for start in range(0, len(rank), block):
        part = rank[start : start + block]
        for k in np.argsort(pool[part[:, 0], 0], kind="stable"):
            yield start + int(k), *map(int, part[k])


def main(seed, out):
    settings, radius, width = CONFIG[seed]
    path = OUT / ("continuous.npy" if seed == 3011 else "integer.npy")
    pool = np.vstack([np.load(BANK), np.load(ALTERNATE)])
    rank = np.load(path)
    cfg = {
        "seed": seed,
        "budget_s": 180,
        "threads": THREAD_ENV,
        "target": TARGET,
        "settings": settings,
        "radius": radius,
        "width": width,
        "limit": LIMIT,
        "block": 12000,
        "ranking": str(path),
    }
    begin(
        out,
        BASE,
        cfg,
        "Projected phase order",
        "Integer phase ranking improves extension yield",
        [*sources(), path],
    )
    start, cpu = time.monotonic(), time.process_time()
    g = Extension(*settings)
    best = BEST
    counts = Counter()
    nearest = None
    witness = None
    with (out / "grid.jsonl").open("w") as log:
        for order, idx, tilt in schedule(pool, rank, cfg["block"]):
            if time.monotonic() - start >= 178:
                break
            counts["frames"] += 1
            for branch, n, trials in cases(g, pool[idx], TARGET, radius, [tilt, 1 - tilt][:width]):
                counts.update(
                    nodes=n, leaves=len(trials), limited=int(n >= LIMIT or len(trials) >= 512)
                )
                for p in trials:
                    if np.max(np.abs(p[:, 2])) > np.pi:
                        counts["angle"] += 1
                        continue
                    q, area, repair = check_angles(p, g.model.pairs)
                    r = min_enclosing_circle(p[:, :2], p[:, 2])[2]
                    details = {
                        "index": idx,
                        "rank": order,
                        "branch": branch,
                        "angle8": repair,
                        "radius": r,
                        "max_area": float(area.max()),
                        "bad": np.flatnonzero(area > 1e-6).tolist(),
                    }
                    counts.update(smaller=int(r < TARGET), area_pass=int(q is not None))
                    if q is not None:
                        best = checkpoint(out, q, best, counts, log, details)
                    elif r < TARGET and (nearest is None or area.max() < nearest["max_area"]):
                        nearest = details
                        witness = p
            if counts["frames"] % 1000 == 1:
                write_report(
                    out / "progress.json", {"counts": counts, "best": best, "nearest": nearest}
                )
            if counts["frames"] % cfg["block"] == 0:
                write_report(
                    out / f"prefix_{counts['frames']}.json",
                    {
                        "counts": counts,
                        "best": best,
                        "nearest": nearest,
                        "cpu_s": time.process_time() - cpu,
                        "wall_s": time.monotonic() - start,
                    },
                )
        if witness is not None:
            dst = out / "area_failure.json"
            nearest["sha256"] = write_candidate(
                dst, [dict(zip(("x", "y", "theta"), map(float, r), strict=True)) for r in witness]
            )
            verdict = score_file(dst)
            nearest.update(valid=verdict.valid, errors=verdict.errors)
            if verdict.valid:
                best = checkpoint(out, witness, best, counts, log, nearest)
    search = {
        "counts": counts,
        "nearest": nearest,
        "source_official_radius": BEST,
        "best_official_radius": best,
        "search_cpu_s": time.process_time() - cpu,
        "search_wall_s": time.monotonic() - start,
    }
    write_report(out / "search.json", search)
    write_report(out / "result.json", verify(out, search))
    print(seed, counts, best, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("seed", type=int, choices=[0, *CONFIG])
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    if args.seed:
        main(args.seed, args.out)
    else:
        control(args.out)
