"""Search the joint support bank and the scalar-selected frames."""

import argparse
from pathlib import Path

from corner import Corner
from directions import Displaced, FixedSupport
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
    parser.add_argument("seed", type=int, choices=(*range(2301, 2307), 2311, 2312))
    parser.add_argument("--run-id")
    parser.add_argument("--replay", action="store_true")
    args = parser.parse_args()
    deep = args.seed > 2310
    fixed = args.seed == 2311
    arm = "d" if deep else "c"
    out = ROOT / (args.run_id or f"r23{arm}_s{args.seed}")
    solver = FixedSupport if fixed else Displaced if deep else Corner
    if args.replay:
        replay(out, solver)
        return
    pool = ROOT / "r23d_bank" / ("fixed.npy" if fixed else "free.npy") if deep else OUT / "pool.npy"
    cfg = {
        "seed": args.seed,
        "budget_s": 240 if deep else 300,
        "threads": THREAD_ENV,
        "workers": 1 if deep else 6,
        "part": 0 if deep else args.seed - 2301,
        "settings": [670, 0.0077, 1120, 0, 0] if deep else [505, 0.0077, 940, 0, 0],
        "kernel": {
            "radius": 0.109 if fixed else 0.099 if deep else 0.075,
            "limit": 1250000 if deep else 125000,
            "count": 3,
            "reuse": 530,
        },
        "pool": str(pool),
        "pool_sha256": sha256_file(pool),
        "modes_sha256": sha256_file(MODES),
        "initial_sha256": sha256_file(INITIAL),
    }
    files = [
        Path("experiments") / n
        for n in (
            "r23/pilot23.py",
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
    if deep:
        files.append(Path("experiments/r23/nearby.py"))
    label = (
        "Fixed support strip"
        if fixed
        else "Radius selected frames"
        if deep
        else "Corner translation fit"
    )
    begin(out, BASE, cfg, label, label + " can improve on the accepted radius", files)
    best = score_file(BASE).score
    report = run(out, cfg, best, solver) | {"source_official_radius": best}
    write_report(out / "search.json", report)
    write_report(out / "result.json", verify(out, report))
    print(out.name, report, flush=True)


if __name__ == "__main__":
    main()
