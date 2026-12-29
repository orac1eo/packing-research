"""Scan the part of the support band omitted by the R50 upper guard."""

import argparse
from pathlib import Path

import runner50
from paired import RUNS

HERE = Path("experiments/r51")


def main(seed: int, out: Path) -> None:
    runner50.MARGIN = 1.3e-12
    runner50.WIDTH = 8.5e-7
    runner50.SOURCES.append(HERE / "extend51.py")
    cfg = runner50.settings(seed - 80)
    cfg.update(seed=seed, budget_s=270, window=0.115, offset=14)
    runner50.run(out, cfg)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("seed", type=int, choices=(5101, 5102))
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    main(args.seed, args.out or RUNS / f"r51a_s{args.seed}")
