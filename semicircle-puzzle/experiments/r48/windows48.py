"""Compare a wide central traversal with displaced contact windows."""

import argparse
from pathlib import Path

import numpy as np
from pilot41 import BEST, RUNS, SUPPORT, run
from pilot46 import BENCHMARK, DualProjected, Projected
from pilot46 import config as previous
from tail45 import NORMALS

HERE = Path("experiments/r48")
FILES = [
    HERE / "windows48.py",
    HERE.parent / "r46/pilot46.py",
    HERE.parent / "r46/order46.py",
    HERE.parent / "r45b/projected45.py",
    HERE.parent / "r45/tail45.py",
    BENCHMARK,
    NORMALS,
]


def config(seed: int) -> dict:
    k = (seed - 4801) % 2
    central = seed >= 4831
    cfg = previous(4631 + k)
    cfg.update(
        seed=seed,
        budget_s=720,
        block=2304 if central else 9600,
        target=SUPPORT + 5e-10 if central else BEST - 2e-10,
        trust=1750 if central else 1550,
        spread=410,
        limit=430000 if central else 98000,
        previous=[],
        skip_previous=False,
        pad=np.maximum(cfg["pad"], 0.006).tolist(),
        radius=(0.095 if k else 0.094) if central else 0.059,
        prefix_offset=(3 if k else 2) if central else 8,
        shift=0.0 if central else 0.047,
        channels=1 if central else 30,
        method="Wide central QR windows" if central else "Single contact residual displacements",
        hypothesis=(
            "Wider central windows find a smaller layout at feasible cost."
            if central
            else "Concentrated positive slack locates an overlooked lattice solution."
        ),
    )
    return cfg


def model(cfg):
    return DualProjected if cfg["dual"] else Projected


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("seed", type=int, choices=(4831, 4832))
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    cfg = config(args.seed)
    run(args.out or RUNS / f"r48c_s{args.seed}", cfg, extra=FILES, model=model(cfg))
