"""Search restored soft-mode charts with full wall and contact screening."""

import argparse
import time
from collections import Counter
from pathlib import Path

import numpy as np
from _ledger import now_utc
from conflicts import BASE, BEST, TARGET, read, write_report
from coupled import CPP, Coupled, library
from extend import BANK, CONTROL
from geometric import check_angles
from pilot import THREAD_ENV, begin, checkpoint, verify
from pilot28 import order
from search import INITIAL

from semipack.geometry import min_enclosing_circle
from semipack.io import sha256_file

# Reference displacement, mode scale, mean slack, allowance scale, ball radius.
CHARTS = {
    2901: ((450, 110), 490, 0.0075, 900, 0.083),
    2902: ((750, 270), 445, 0.0074, 800, 0.078),
    2903: ((270, -200), 425, 0.0075, 800, 0.078),
    2904: ((-150, 250), 450, 0.0075, 820, 0.078),
}


def prepare(out):
    out.mkdir()
    write_report(
        out / "manifest.json",
        {
            "created_utc": now_utc(),
            "charts": CHARTS,
            "seed": "deterministic",
            "budget_cpu_s": 90,
            "hypothesis": "Additional shifted charts preserve the positive control",
            "inputs": {str(f): sha256_file(f) for f in files()},
        },
    )
    start, cpu = time.monotonic(), time.process_time()
    library(CPP)
    expected = read(BASE)
    anchor = np.load(BANK, mmap_mode="r")[CONTROL]
    rows = []
    for seed, settings in CHARTS.items():
        model = Coupled(*settings[:4])
        for radius in (settings[4], 0.098):
            cases = list(model.candidates(anchor, BEST + 1e-9, radius, 350000, 3, 800))
            recovered = any(
                np.array_equal(p, expected) for _, _, _, trials in cases for p in trials
            )
            rows.append(
                {
                    "seed": seed,
                    "radius": radius,
                    "recovered": recovered,
                    "nodes": sum(r[1] for r in cases),
                    "leaves": sum(r[2] for r in cases),
                }
            )
            print(rows[-1], flush=True)
            if recovered:
                break
    write_report(
        out / "result.json",
        {"cases": rows, "wall_s": time.monotonic() - start, "cpu_s": time.process_time() - cpu},
    )


def files():
    return [
        INITIAL,
        CPP,
        BANK,
        BASE,
        *[
            Path("experiments") / f
            for f in (
                "r29/pilot29.py",
                "r29/coupled.py",
                "r29/stress29.py",
                "r28/extend.py",
                "r28/pilot28.py",
                "r24/geometric.py",
                "r17b/project.py",
            )
        ],
    ]


def run(seed, out):
    cfg = {
        "seed": seed,
        "threads": THREAD_ENV,
        "budget_s": 180,
        "target": TARGET,
        "chart": CHARTS[seed],
        "block": 24000,
        "limit": 180000,
        "reuse": 800,
        "tilts": 2,
    }
    begin(
        out,
        BASE,
        cfg,
        "Coupled curvature",
        "Shifted charts extend a profiled assignment below the leader",
        files(),
    )
    start, cpu = time.monotonic(), time.process_time()
    model = Coupled(*CHARTS[seed][:4])
    pool = np.load(BANK)
    counts = Counter()
    best = BEST
    near = None
    with (out / "grid.jsonl").open("w") as log:
        for idx in order(pool, 0, 1, cfg["block"]):
            if time.monotonic() - start > 178:
                break
            counts["frames"] += 1
            for branch, n, h, trials in model.candidates(
                pool[idx], TARGET, CHARTS[seed][4], cfg["limit"], cfg["tilts"], cfg["reuse"]
            ):
                counts.update(nodes=n, leaves=h, limited=int(n >= cfg["limit"] or h >= 512))
                for p in trials:
                    if np.max(abs(p[:, 2])) > np.pi:
                        counts["invalid_angle"] += 1
                        continue
                    q, areas, change = check_angles(p, model.model.pairs)
                    r = min_enclosing_circle(p[:, :2], p[:, 2])[2]
                    rec = {
                        "index": int(idx),
                        "branch": branch,
                        "angle_repair": change,
                        "radius": r,
                        "max_area": float(max(areas)),
                        "bad": np.flatnonzero(areas > 1e-6).tolist(),
                    }
                    counts["small"] += int(r < TARGET)
                    if near is None or rec["max_area"] < near["max_area"]:
                        near = rec
                    if q is not None:
                        counts["area_pass"] += 1
                        best = checkpoint(out, q, best, counts, log, rec)
            if counts["frames"] % 1000 == 1:
                write_report(
                    out / "progress.json", {"best": best, "counts": counts, "nearest": near}
                )
    result = {
        "counts": counts,
        "nearest": near,
        "best_official_radius": best,
        "source_official_radius": BEST,
        "search_cpu_s": time.process_time() - cpu,
        "search_wall_s": time.monotonic() - start,
    }
    write_report(out / "search.json", result)
    write_report(out / "result.json", verify(out, result))
    print(seed, counts, best, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("seed", type=int, choices=[0, *CHARTS])
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    if args.seed:
        run(args.seed, args.out)
    else:
        prepare(args.out)
