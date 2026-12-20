"""Rank joint changes of the four relative centers or a fourth twist level."""

import argparse
from pathlib import Path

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
from slices import Slices, np

WIDE = ROOT / "r20a_tube/pool.npy"


class Extended(Slices):
    def fixed(self, anchor):
        """Use signed grid offsets instead of the 5 by 5 codebook."""
        neutral = np.r_[anchor[:2], [12] * 4, anchor[10]]
        base, x, D = super().fixed(neutral)
        offsets = anchor[2:10].reshape(4, 2)
        ids = [2, 8, 11, 9]
        base[ids, :2] += offsets
        # The first two columns map grid changes of body 0 to the common frame.
        x.reshape(15, 3)[ids, :2] += offsets @ D[:2, :2].T
        return base, x, D


class Fourth(Slices):
    @staticmethod
    def angles(base, count):
        if count != 1:
            raise ValueError("Expected one additional choice")
        diff = base[3, 2] - base[0, 2]
        target, cost = (-3141594, 0.18926294) if diff < 0 else (3141591, 0.28501247)
        return [(target - diff, cost)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=int, choices=(2001, 2002, 2003, 2004, 2011, 2012))
    parser.add_argument("--run-id")
    parser.add_argument("--replay", action="store_true")
    args = parser.parse_args()
    fourth = args.seed > 2010
    arm = "c" if fourth else "b"
    out = ROOT / (args.run_id or f"r20{arm}_s{args.seed}")
    model = Fourth if fourth else Extended
    if args.replay:
        replay(out, model)
        return
    pool = POOL if fourth else WIDE
    cfg = {
        "seed": args.seed,
        "part": args.seed % 10 - 1,
        "workers": 2 if fourth else 4,
        "budget_s": 300,
        "threads": THREAD_ENV,
        "settings": [365, 0.007, 810] if fourth else [405, 0.007, 865],
        "kernel": {
            "radius": 0.068 if fourth else 0.081,
            "limit": 190000,
            "count": 1 if fourth else 3,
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
            "r20/wide.py",
            "r20/tube.cpp",
            "r20/scan.py",
            "r19/slices.py",
            "r19/run_slices.py",
            "r17b/project.py",
            "r17b/branch.cpp",
            "r17b/curvature.py",
            "r15/search.py",
            "r14b/pose.py",
            "r12_search.py",
            "r13c_stress.py",
            "r7_contacts.py",
            "r6_area.py",
        )
    ]
    label = "Fourth relative tilt" if fourth else "Offsets along weak contact"
    begin(out, BASE, cfg, label, label + " can improve on the accepted radius", files)
    best = score_file(BASE).score
    report = run(out, cfg, best, model) | {"source_official_radius": best}
    write_report(out / "search.json", report)
    write_report(out / "result.json", verify(out, report))
    print(out.name, report, flush=True)


if __name__ == "__main__":
    main()
