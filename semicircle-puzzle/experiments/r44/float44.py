"""Broaden residual windows only along the two common wall translations."""

import argparse
from pathlib import Path

import numpy as np
from paired import FIXED
from pilot41 import BEST, RUNS, SUPPORT, Shell, parameters, run

HERE = Path("experiments/r44")


def metric(a: np.ndarray, weights: np.ndarray, scale: float) -> np.ndarray:
    """Scale the two-dimensional wall motion subspace and leave its complement alone."""
    jac = weights[:, None] * a[:, 45:47]
    jac[:30] = 0
    jac[FIXED] = 0
    u = np.linalg.qr(jac, mode="reduced")[0]
    return np.eye(len(a)) + (scale - 1) * (u @ u.T)


class Floating(Shell):
    def __init__(self, k: int, spread: float, trust: float):
        super().__init__(k, spread, trust)
        self.projection = metric(self.a, self.w, 0.50)
        self.fit[:41] = self.projection @ self.fit[:41]

    def residual_metric(self, weight):
        return weight @ self.projection.T


def suffix(rank, bank, cfg):
    """Visit only tasks absent from the enlarged-contact pilot on this branch."""
    explored = np.load(cfg["previous"])
    return rank[~np.isin(rank, explored)]


def config(seed: int) -> dict:
    k = (seed - 4431) % 2
    tail = seed >= 4433
    cfg = parameters(4101)
    cfg.update(
        seed=seed,
        branch=k,
        part=0,
        workers=1,
        block=18000 if tail else 6000,
        target=BEST - 2e-10 if tail else SUPPORT + 6e-10,
        radius=0.070 if tail else 0.077,
        spread=370 if tail else 460,
        trust=1300 if tail else 1650,
        pad=0.018 if tail else 0.006,
        fixed_pad=0.0015,
        limit=230000,
        method="Translation-adjusted residual ellipsoid",
        hypothesis="Allowing common wall motion captures a different competitive lattice vector.",
        previous=str(RUNS / f"r41d_s{4113 + k}/visited.npy"),
        skip_previous=tail,
        translation_scale=0.50,
    )
    return cfg


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("seed", type=int, choices=range(4431, 4435))
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    cfg = config(args.seed)
    run(
        args.out or RUNS / f"r44d_s{args.seed}",
        cfg,
        extra=[HERE / "float44.py", Path(cfg["previous"])],
        model=Floating,
        selector=suffix if cfg["skip_previous"] else None,
    )
