"""Extend independent core assignments with the full set of wall triples."""

import argparse
import time
from collections import Counter
from pathlib import Path

import numpy as np
from calibrate28 import SETTINGS
from conflicts import BASE, BEST, ROOT, TARGET, write_report
from extend import ALTERNATE, BANK, PACKED, Extension
from geometric import check_angles
from pilot import THREAD_ENV, begin, checkpoint, verify
from search import INITIAL

from semipack.geometry import min_enclosing_circle
from semipack.io import sha256_file, write_candidate
from semipack.official import score_file

SEEDS = (2801, 2802, 2803, 2804, 2811, 2812)


def order(pool, part, workers, block):
    """Split contiguous angle runs inside each ranked block."""
    for start in range(0, len(pool), block):
        keys = np.argsort(pool[start : start + block, 0], kind="stable") + start
        yield from np.array_split(keys, workers)[part]


def main(seed, out):
    displaced = seed > 2810
    path = ALTERNATE if seed == 2812 else BANK
    pool = np.load(path)
    cfg = {
        "seed": seed,
        "pool": str(path),
        "pool_sha256": sha256_file(path),
        "threads": THREAD_ENV,
        "budget_s": 225,
        "part": 0 if displaced else seed - 2801,
        "workers": 1 if displaced else 4,
        "block": 32000 if displaced else 120000,
        "settings": SETTINGS[int(displaced)],
        "target": TARGET,
        "radius": 0.079 if displaced else 0.075,
        "limit": 160000,
        "reuse": 850,
    }
    files = [
        INITIAL,
        PACKED,
        *[
            Path("experiments") / name
            for name in (
                "r28/pilot28.py",
                "r28/extend.py",
                "r28/calibrate28.py",
                "r27/angles.py",
                "r24/geometric.py",
                "r23/corner.py",
                "r21/directions.py",
                "r19/slices.py",
                "r15/search.py",
            )
        ],
    ]
    begin(
        out,
        BASE,
        cfg,
        "Complete profiled extension",
        "More angular assignments pass the full geometry screen",
        files,
    )
    start, cpu = time.monotonic(), time.process_time()
    g = Extension(*cfg["settings"])
    best = BEST
    counts = Counter()
    worst = Counter()
    near = None
    witness = None
    with (out / "grid.jsonl").open("w") as log:
        for idx in order(pool, cfg["part"], cfg["workers"], cfg["block"]):
            if time.monotonic() - start > 223:
                break
            counts["frames"] += 1
            for branch, n, h, trials in g.candidates(
                pool[idx], TARGET, cfg["radius"], cfg["limit"], 3, cfg["reuse"]
            ):
                counts.update(nodes=n, leaves=h, limited=int(n >= cfg["limit"] or h >= 512))
                for p in trials:
                    if np.max(abs(p[:, 2])) > np.pi:
                        counts["skipped"] += 1
                        continue
                    r = min_enclosing_circle(p[:, :2], p[:, 2])[2]
                    q, areas, change = check_angles(p, g.model.pairs)
                    counts["smaller"] += int(r < TARGET)
                    counts["area_pass"] += int(q is not None)
                    info = {
                        "index": int(idx),
                        "branch": branch,
                        "mec": r,
                        "angle8": change,
                        "max_area": float(areas.max()),
                        "bad": np.flatnonzero(areas > 1e-6).tolist(),
                    }
                    if q is None:
                        worst[str(g.model.edges[areas.argmax()].tolist())] += 1
                        if r < TARGET and (near is None or info["max_area"] < near["max_area"]):
                            near = info
                            witness = p
                    elif r < best + 1e-9:
                        best = checkpoint(out, q, best, counts, log, info)
            if counts["frames"] % 1000 == 1:
                write_report(
                    out / "progress.json",
                    {"counts": counts, "nearest": near, "best": best, "worst": worst},
                )
    search = {
        "counts": counts,
        "worst": worst,
        "nearest": near,
        "basis_count": g.reductions,
        "source_official_radius": BEST,
        "best_official_radius": best,
        "search_cpu_s": time.process_time() - cpu,
        "search_wall_s": time.monotonic() - start,
    }
    if witness is not None:
        path = out / "rejected.json"
        near["sha256"] = write_candidate(
            path, [dict(zip(("x", "y", "theta"), map(float, r), strict=True)) for r in witness]
        )
        check = score_file(path)
        near["official_valid"] = check.valid
        near["errors"] = check.errors
        if check.valid:
            with (out / "grid.jsonl").open("a") as log:
                search["best_official_radius"] = checkpoint(out, witness, best, counts, log, near)
    write_report(out / "search.json", search)
    write_report(out / "result.json", verify(out, search))
    print(seed, counts, search["best_official_radius"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("seed", type=int, choices=SEEDS)
    parser.add_argument("--run-id")
    args = parser.parse_args()
    label = "b" if args.seed < 2810 else "c"
    main(args.seed, ROOT / (args.run_id or f"r28{label}_s{args.seed}"))
