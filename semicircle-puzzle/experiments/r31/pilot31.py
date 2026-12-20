"""Compare capped and full contact budgets in a matched integer search."""

import argparse
import time
from collections import Counter
from pathlib import Path

import numpy as np
from conflicts import BASE, BEST, TARGET, write_report
from geometric import check_angles
from pilot import THREAD_ENV, begin, checkpoint, verify
from pilot30 import ALTERNATE, BANK, LIMIT, OUT, cases, schedule, sources
from pricing import CONFIG, SLACK, SOURCE, price

from semipack.geometry import min_enclosing_circle
from semipack.io import write_candidate
from semipack.official import score_file

ORDER = OUT / "integer.npy"
BLOCK = 2000


def run(seed: int, out: Path):
    shift, full, template, radius = CONFIG[seed]
    target = TARGET if template else BEST - 1e-12
    cfg = {
        "seed": seed,
        "shift": shift,
        "full": full,
        "template": template,
        "radius": radius,
        "target": target,
        "threads": THREAD_ENV,
        "budget_s": 180,
        "block": BLOCK,
        "limit": LIMIT,
    }
    begin(
        out,
        BASE,
        cfg,
        "Price the polygon area budget",
        "Using the entire cap improves grid yield",
        [*sources(), ORDER, SLACK, SOURCE, Path("experiments/r31/pilot31.py")],
    )
    t, cpu = time.perf_counter(), time.process_time()
    pool = np.vstack([np.load(BANK), np.load(ALTERNATE)])
    g, _ = price(seed)
    best = BEST
    counts = Counter()
    closest = None
    saved = None

    def report():
        return {
            "counts": counts,
            "nearest": closest,
            "source_official_radius": BEST,
            "best_official_radius": best,
            "search_cpu_s": time.process_time() - cpu,
            "search_wall_s": time.perf_counter() - t,
        }

    with (out / "grid.jsonl").open("w") as log:
        for rank, index, tilt in schedule(pool, np.load(ORDER), BLOCK):
            if time.perf_counter() - t >= 177:
                break
            counts["frames"] += 1
            for branch, n, trials in cases(g, pool[index], target, radius, [tilt, 1 - tilt]):
                counts.update(
                    nodes=n, limited=int(n >= LIMIT or len(trials) >= 512), leaves=len(trials)
                )
                for p in trials:
                    if abs(p[:, 2]).max() > np.pi:
                        counts["angle"] += 1
                        continue
                    q, areas, change = check_angles(p, g.model.pairs)
                    trial = p if q is None else q
                    r = min_enclosing_circle(trial[:, :2], trial[:, 2])[2]
                    counts.update(
                        under_leader=int(r < TARGET),
                        under_best=int(r < BEST),
                        area_pass=int(q is not None),
                    )
                    row = {
                        "index": index,
                        "rank": rank,
                        "branch": branch,
                        "angle8": change,
                        "radius": r,
                        "max_area": float(areas.max()),
                        "bad": np.flatnonzero(areas > 1e-6).tolist(),
                    }
                    if q is not None:
                        best = checkpoint(out, q, best, counts, log, row)
                    elif r < TARGET and (closest is None or areas.max() < closest["max_area"]):
                        closest, saved = row, p
            if counts["frames"] % BLOCK == 0:
                write_report(out / f"prefix_{counts['frames']}.json", report())
        if saved is not None:
            path = out / "area_failure.json"
            closest["sha256"] = write_candidate(
                path, [dict(zip(("x", "y", "theta"), map(float, p), strict=True)) for p in saved]
            )
            verdict = score_file(path)
            closest.update(valid=verdict.valid, errors=verdict.errors)
            if verdict.valid:
                best = checkpoint(out, saved, best, counts, log, closest)
    data = report()
    write_report(out / "search.json", data)
    write_report(out / "result.json", verify(out, data))
    print(seed, counts, best, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("seed", type=int, choices=CONFIG)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    run(args.seed, args.out)
