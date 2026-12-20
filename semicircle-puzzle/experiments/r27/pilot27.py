"""Spend the saved basis reductions on new orientations and tilt differences."""

import argparse
import time
from collections import Counter
from pathlib import Path

import numpy as np
from angles import PACKED, Window
from conflicts import BASE, BEST, FRAMES, ROOT, TARGET, read, source, write_report
from free26 import THREAD_ENV, begin, checkpoint, verify
from geometric import check_angles

from semipack.geometry import min_enclosing_circle
from semipack.io import sha256_file


def schedule(p, seed):
    """Shuffle contiguous angle blocks within the same signed-angle chart."""
    lo = int(-3141400 - np.min(p[:, 2]) * 1e6)
    hi = int(3141400 - np.max(p[:, 2]) * 1e6)
    starts = [z for z in range(lo, hi - 256, 256) if z > 3500 or z < -3756]
    rng = np.random.default_rng(seed)
    for start in rng.permutation(starts):
        for angle in range(int(start), int(start) + 256):
            for tilt in (0, 1, -1):
                yield angle, tilt


def main(seed, out):
    frame = (*FRAMES, 0)[seed - 2701]
    path = source(frame) if frame else BASE
    p = read(path)
    cfg = {
        "seed": seed,
        "frame": frame,
        "input_sha256": sha256_file(path),
        "threads": THREAD_ENV,
        "budget_s": 180,
        "reg": 0.00014,
        "mean": 0.010,
        "target": TARGET,
        "radii": [0.096, 0.108, 0.118],
        "limit": 180000,
    }
    files = [
        Path("experiments/r27/pilot27.py"),
        PACKED,
        Path("experiments/r27/angles.py"),
        Path("experiments/r26/free26.py"),
        Path("experiments/r25/conflicts.py"),
        Path("experiments/r24/geometric.py"),
    ]
    begin(
        out,
        BASE,
        cfg,
        "Signed rotation windows",
        "New tilted orientations permit a smaller circle",
        files,
    )
    start, cpu = time.monotonic(), time.process_time()
    model = Window(p, cfg["reg"], "packed")
    best = BEST
    counts = Counter()
    nearest = None
    with (out / "grid.jsonl").open("w") as log:
        for i, (angle, tilt) in enumerate(schedule(p, seed)):
            if time.monotonic() - start > 178:
                break
            radius = cfg["radii"][(i // 3 + seed) % 3]
            q, n, h = model.search(angle, tilt, TARGET, radius, cfg["limit"], cfg["mean"])
            counts.update(visits=1, nodes=n, leaves=h, limited=int(n >= cfg["limit"] or h >= 512))
            if q is None:
                counts["skipped"] += 1
                continue
            counts["passed"] += len(q)
            for trial in q:
                rows, areas, change = check_angles(trial, model.g.pairs)
                r = min_enclosing_circle(trial[:, :2], trial[:, 2])[2]
                counts["small"] += int(r < best)
                counts["area_pass"] += int(rows is not None)
                record = {
                    "angle": angle,
                    "tilt": tilt,
                    "radius": r,
                    "max_area": float(max(areas)),
                    "bad": np.flatnonzero(areas > 1e-6).tolist(),
                    "angle_repair": change,
                }
                if nearest is None or record["max_area"] < nearest["max_area"]:
                    nearest = record
                if rows is not None and np.max(abs(rows[:, 2])) <= np.pi:
                    best = checkpoint(out, rows, best, counts, log, record)
            if i % 5000 == 0:
                write_report(
                    out / "progress.json", {"counts": counts, "nearest": nearest, "angle": angle}
                )
    search = {
        "counts": counts,
        "reductions": model.reductions,
        "nearest": nearest,
        "source_official_radius": BEST,
        "best_official_radius": best,
        "search_cpu_s": time.process_time() - cpu,
        "search_wall_s": time.monotonic() - start,
    }
    write_report(out / "search.json", search)
    write_report(out / "result.json", verify(out, search))
    print(seed, search, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("seed", type=int, choices=range(2701, 2705))
    parser.add_argument("--run-id")
    args = parser.parse_args()
    main(args.seed, ROOT / (args.run_id or f"r27c_s{args.seed}"))
