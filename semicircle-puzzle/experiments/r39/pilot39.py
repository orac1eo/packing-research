"""Measure core diversity inside the released tree and check all completed grids."""

import argparse
import time
from collections import Counter
from pathlib import Path

import numpy as np
from geometric import check_angles
from grid36 import BASE, BEST, LEADER
from paired import RUNS, SOURCE, sha256_file, write_report
from pilot28 import order
from r6_area import verify
from r7_contacts import begin, checkpoint
from release39 import CAPACITY, CORE_COLS, CPP, DRIVER, Released

from semipack.geometry import min_enclosing_circle
from semipack.io import write_candidate
from semipack.official import score_file

PILOT = Path("experiments/r39/pilot39.py")


def unique_angles(bank):
    first = np.unique(bank[:, 0], return_index=True)[1]
    return bank[np.sort(first)]


def relative_core(p):
    z = np.rint(p * 1e6).astype(np.int64)
    z[:, :2] -= z[1, :2].copy()
    return z.ravel()[CORE_COLS]


def run(out, cfg, bank):
    begin(
        out,
        BASE,
        cfg,
        "Released centers and quadratic cuts",
        "More than one integer core per angle can complete under the target.",
        [
            CPP,
            DRIVER,
            PILOT,
            bank,
            Path("experiments/r38/curved.py"),
            Path("experiments/r37/paired.py"),
        ],
    )
    start, cpu = time.perf_counter(), time.process_time()
    pool = unique_angles(np.load(bank))
    counts = Counter()
    g = Released(cfg["branch"], cfg["spread"], cfg["weight"], cfg["trust"])
    best = BEST
    sample = []
    nearest = None
    failed = None
    with (out / "grid.jsonl").open("w") as log:
        for idx in order(pool, cfg["part"], cfg["workers"], cfg["block"]):
            if time.perf_counter() - start > cfg["budget_s"] - 2:
                break
            angle = int(pool[idx, 0])
            original = pool[idx, 1:9]
            counts["angles"] += 1
            visited = set()
            for tilt, n, total, prefix, poses in g.explore(
                angle, cfg["target"], cfg["radius"], cfg["limit"], cfg["tilts"], cfg["reuse"]
            ):
                counts.update(
                    nodes=n,
                    leaves=len(poses),
                    prefixes=total,
                    unlogged=total - len(prefix),
                    capped=int(n >= cfg["limit"] or len(poses) >= CAPACITY),
                )
                visited.update(tuple(v) for v in prefix[:, :8].tolist())
                for p in poses:
                    if max(abs(p[:, 2])) > np.pi:
                        counts["angle_skips"] += 1
                        continue
                    new = not np.array_equal(relative_core(p)[:8], original)
                    counts["changed_leaves"] += int(new)
                    q, areas, change = check_angles(p, g.model.pairs)
                    radius = min_enclosing_circle(p[:, :2], p[:, 2])[2]
                    counts.update(below_leader=int(radius < LEADER), area_pass=int(q is not None))
                    info = {
                        "angle": angle,
                        "tilt": tilt,
                        "angle8": change,
                        "max_area": max(areas),
                        "radius": radius,
                        "changed": new,
                        "bad": g.model.edges[areas > 1e-6].tolist(),
                    }
                    if q is not None:
                        best = checkpoint(out, q, best, counts, log, info)
                    elif radius < LEADER and (nearest is None or max(areas) < nearest["max_area"]):
                        nearest = info
                        failed = p
            changed = len(visited) - int(tuple(original) in visited)
            counts.update(
                distinct_positions=len(visited),
                changed_positions=changed,
                several=int(len(visited) > 1),
                has_alternative=int(changed > 0),
            )
            if len(sample) < 4 and len(visited) > 1:
                sample.append(
                    {"angle": angle, "control": original.tolist(), "examples": sorted(visited)[:4]}
                )
            if counts["angles"] % 1000 == 1:
                write_report(
                    out / "progress.json", {"counts": counts, "best": best, "nearest": nearest}
                )
        if failed is not None:
            path = out / "rejected.json"
            nearest["sha256"] = write_candidate(
                path, [dict(zip(("x", "y", "theta"), row, strict=True)) for row in failed]
            )
            verdict = score_file(path)
            nearest["errors"] = verdict.errors
            if verdict.valid:
                best = checkpoint(out, failed, best, counts, log, nearest)
    report = {
        "counts": counts,
        "samples": sample,
        "nearest": nearest,
        "best_official_radius": best,
        "source_official_radius": BEST,
        "search_cpu_s": time.process_time() - cpu,
        "search_wall_s": time.perf_counter() - start,
    }
    write_report(out / "search.json", report)
    write_report(out / "result.json", verify(out, report))
    print(cfg["seed"], best, counts)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("seed", type=int, choices=range(3901, 3907))
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    part = args.seed - 3901
    cfg = {
        "seed": args.seed,
        "branch": part // 3,
        "part": part % 3,
        "workers": 3,
        "budget_s": 240,
        "target": LEADER + 3e-10,
        "weight": 0.76,
        "radius": 0.082,
        "spread": 310,
        "trust": 880,
        "block": 16000,
        "tilts": 2,
        "limit": 130000,
        "reuse": 1100,
        "bank": sha256_file(SOURCE),
    }
    run(args.out or RUNS / f"r39b_s{args.seed}", cfg, SOURCE)


if __name__ == "__main__":
    main()
