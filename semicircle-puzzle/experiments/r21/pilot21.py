"""Run four displaced fits and two support-conditioned searches."""

import argparse
from pathlib import Path

from directions import Displaced, FixedSupport
from run_slices import (
    BASE,
    INITIAL,
    MODES,
    POOL,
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

SHIFTS = ((850, 0), (-850, 0), (0, 590), (0, -590))
OPTIONS = ROOT / "r21d_bank/pool.npy"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=int, choices=(2101, 2102, 2103, 2104, 2111, 2112))
    parser.add_argument("--run-id")
    parser.add_argument("--replay", action="store_true")
    args = parser.parse_args()
    fixed = args.seed > 2110
    arm = "d" if fixed else "c"
    out = ROOT / (args.run_id or f"r21{arm}_s{args.seed}")
    model = FixedSupport if fixed else Displaced
    if args.replay:
        replay(out, model)
        return
    pool = OPTIONS if fixed else POOL
    cfg = {
        "seed": args.seed,
        "part": args.seed % 10 - 1 if fixed else 0,
        "workers": 2 if fixed else 1,
        "budget_s": 270,
        "threads": THREAD_ENV,
        "settings": [475, 0.008, 1020, 0, 0]
        if fixed
        else [245, 0.008, 670, *SHIFTS[args.seed - 2101]],
        "kernel": {
            "radius": 0.102 if fixed else 0.069,
            "limit": 1200000 if fixed else 90000,
            "count": 3,
            "reuse": 430,
        },
        "pool": str(pool),
        "pool_sha256": sha256_file(pool),
        "modes_sha256": sha256_file(MODES),
        "initial_sha256": sha256_file(INITIAL),
    }
    files = [
        Path("experiments") / n
        for n in (
            "r21/pilot21.py",
            "r21/directions.py",
            "r21/compare.py",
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
    label = "Prescribed support centers" if fixed else "Displaced tangent"
    begin(out, BASE, cfg, label, label + " can improve on the accepted radius", files)
    best = score_file(BASE).score
    report = run(out, cfg, best, model) | {"source_official_radius": best}
    write_report(out / "search.json", report)
    write_report(out / "result.json", verify(out, report))
    print(out.name, report, flush=True)


if __name__ == "__main__":
    main()
