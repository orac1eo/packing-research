"""Search only the new, physically decoded printed cores from the simplex scan."""

import argparse
from pathlib import Path

from domains43 import HERE
from pilot41 import BEST, RUNS, SUPPORT, parameters, run


def config(seed: int) -> dict:
    k = (seed - 4311) % 2
    wide = seed >= 4313
    cfg = parameters(4101)
    cfg.update(
        seed=seed,
        branch=k,
        part=0,
        workers=1,
        block=18000 if wide else 48000,
        target=BEST - 1e-10 if wide else SUPPORT + 6e-10,
        spread=485 if wide else 360,
        trust=1750 if wide else 1250,
        radius=0.079 if wide else 0.068,
        pad=0.009 if wide else 0.004,
        fixed_pad=0.0015,
        limit=250000,
        method="Complete previously omitted cores",
        hypothesis="Integer grids omitted by the old offset or price cuts improve the score.",
    )
    return cfg


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("seed", type=int, choices=range(4311, 4315))
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    cfg = config(args.seed)
    folder = RUNS / f"r43d_filter{cfg['branch']}"
    run(
        args.out or RUNS / f"r43d_s{args.seed}",
        cfg,
        extra=[HERE / "pilot43.py", HERE / "filter43.py", folder / "result.json"],
        schedule_files=(folder / "rows.npy", folder / "rank.npy"),
    )
