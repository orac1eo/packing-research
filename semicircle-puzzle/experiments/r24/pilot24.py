"""Recheck relaxed leaves in new and complementary orientation banks."""

import argparse
from pathlib import Path

from geometric import Geometric
from rank23 import OUT
from run_slices import (
    BASE,
    INITIAL,
    MODES,
    ROOT,
    THREAD_ENV,
    begin,
    replay,
    run,
    score_file,
    sha256_file,
    verify,
    write_report,
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=int, choices=(*range(2401, 2404), *range(2411, 2414)))
    parser.add_argument("--run-id")
    parser.add_argument("--replay", action="store_true")
    args = parser.parse_args()
    prior = args.seed > 2410
    part = args.seed % 10 - 1
    arm = "c" if prior else "b"
    out = ROOT / (args.run_id or f"r24{arm}_s{args.seed}")
    solver = Geometric
    if args.replay:
        replay(out, solver)
        return
    pool = OUT / "pool.npy" if prior else ROOT / "r24a_bank/pool.npy"
    cfg = {
        "seed": args.seed,
        "budget_s": 240,
        "threads": THREAD_ENV,
        "workers": 3,
        "part": part,
        "skip": 10 * len(range(part, 8000, 3)) if prior else 0,
        "settings": [410, 0.007, 825, -150, -80] if prior else [455, 0.0072, 880, 0, 0],
        "kernel": {
            "radius": 0.072 if prior else 0.076,
            "limit": 130000,
            "count": 3,
            "reuse": 620,
        },
        "pool": str(pool),
        "pool_sha256": sha256_file(pool),
        "modes_sha256": sha256_file(MODES),
        "initial_sha256": sha256_file(INITIAL),
    }
    files = [
        Path("experiments") / n
        for n in (
            "r24/pilot24.py",
            "r24/geometric.py",
            "r24/rescan.py",
            "r24/four.cpp",
            "r23/corner.py",
            "r23/rank23.py",
            "r21/directions.py",
            "r21/joint.cpp",
            "r19/slices.py",
            "r19/run_slices.py",
            "r17b/project.py",
            "r17b/curvature.py",
            "r15/search.py",
            "r14b/pose.py",
            "r12_search.py",
            "r13c_stress.py",
            "r7_contacts.py",
            "r6_area.py",
        )
    ]
    label = "Complementary frames" if prior else "New core assignments"
    begin(out, BASE, cfg, label, label + " can improve on the accepted radius", files)
    best = score_file(BASE).score
    report = run(out, cfg, best, solver) | {"source_official_radius": best}
    write_report(out / "search.json", report)
    write_report(out / "result.json", verify(out, report))
    print(out.name, report, flush=True)


if __name__ == "__main__":
    main()
