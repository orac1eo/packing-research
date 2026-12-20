"""Broaden the joint search on orientations admitting alternative cores."""

import argparse
from pathlib import Path

from pilot39 import BEST, RUNS, run, sha256_file


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("seed", type=int, choices=[3931, 3932])
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    bank = RUNS / "r39c_multi/second.npy"
    cfg = {
        "seed": args.seed,
        "branch": args.seed - 3931,
        "part": 0,
        "workers": 1,
        "budget_s": 150,
        "target": BEST - 1e-10,
        "weight": 0.9,
        "radius": 0.092,
        "spread": 410,
        "trust": 1100,
        "block": 8000,
        "tilts": 3,
        "limit": 140000,
        "reuse": 1100,
        "bank": sha256_file(bank),
        "driver_sha256": sha256_file(Path(__file__)),
    }
    run(args.out or RUNS / f"r39d_s{args.seed}", cfg, bank)


if __name__ == "__main__":
    main()
