"""Compare equal-size prefixes with a wider motion and contact window."""

import argparse
from pathlib import Path

from pilot40 import BEST, HERE, RUNS, run


def settings(seed: int) -> dict:
    return {
        "seed": seed,
        "branch": (seed - 4011) % 2,
        "tilts": 2,
        "skip": 0,
        "budget_s": 180,
        "schedule": "periodic" if seed >= 4013 else "volume",
        "outside": False,
        "spread": 580,
        "trust": 1590,
        "radius": 0.075,
        "pad": 0.009,
        "target": BEST - 1e-10,
        "block": 1500,
        "limit": 150000,
        "reuse": 2600,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("seed", type=int, choices=range(4011, 4015))
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    run(args.out or RUNS / f"r40d_s{args.seed}", settings(args.seed), extra=[HERE / "wide40.py"])
