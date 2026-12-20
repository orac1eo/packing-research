"""Apply curvature-aware cuts to both shells, keeping every printed core identical."""

import argparse
from pathlib import Path

from curved import CPP, DATA, Curved
from grid36 import BEST, LEADER
from paired import RUNS, SOURCE, sha256_file
from pilot37 import search


def run(seed: int, out: Path):
    late = seed >= 3811
    cfg = {
        "seed": seed,
        "budget_s": 135 if late else 240,
        "target": BEST - 1e-10 if late else LEADER + 1e-10,
        "bank": sha256_file(SOURCE),
        "block": 24000,
        "part": seed - (3811 if late else 3801),
        "workers": 3 if late else 6,
        "spread": 440 if late else 320,
        "radius": 0.073 if late else 0.064,
        "limit": 140000,
        "tilts": 3 if late else 2,
        "reuse": 1100,
    }
    search(
        out,
        cfg,
        Curved,
        "Two-mode quadratic contact costs",
        "Directional corrections retain feasible grids missed by a fixed linear pad.",
        [CPP, DATA, Path("experiments/r38/curved.py"), Path("experiments/r38/pilot38.py")],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("seed", type=int, choices=[*range(3801, 3807), *range(3811, 3814)])
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    arm = "c" if args.seed >= 3811 else "b"
    run(args.seed, args.out or RUNS / f"r38{arm}_s{args.seed}")
