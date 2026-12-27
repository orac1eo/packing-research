"""Use conditional second moments to whiten the shell coordinates."""

import argparse
import json
from pathlib import Path

import numpy as np
from curved import DATA, SCALE
from pilot41 import BEST, RUNS, SUPPORT, Shell, parameters, run
from volume40 import tangent

HERE = Path("experiments/r42")


def inverse_root(matrix):
    values, vectors = np.linalg.eigh(matrix)
    if min(values) <= 0:
        raise ValueError("Non-positive covariance")
    return (vectors / np.sqrt(values)) @ vectors.T


def covariance(matrices):
    """Return the hard residual covariance in units S²/(31*32) and mean per S."""
    centered = matrices - matrices.mean(axis=0)
    trace = np.trace(centered, axis1=1, axis2=2)
    gram = np.einsum("ijk,ljk->il", centered, centered)
    # Identity on the zero-sum hyperplane. Project off the constant later.
    return np.eye(len(gram)) + gram / 2 - np.outer(trace, trace) / 124, trace / 62


class Metric(Shell):
    def __init__(self, k, spread, trust):
        super().__init__(k, spread, trust)
        rows, _, _, h = tangent(self, k)
        sample = json.loads(DATA.read_bytes())["charts"][k]["sample"]
        xy = np.array([q["t"] for q in sample]) / SCALE
        root = np.linalg.cholesky(h)
        x, y = (xy @ root).T
        loss = np.array([q["slack"] for q in sample])[:, rows] * self.w[rows]
        a, b, c = np.linalg.lstsq(np.column_stack((x * x, 2 * x * y, y * y)), loss, rcond=None)[0]
        matrices = np.array([[a, b], [b, c]]).transpose(2, 0, 1)
        cov, mean = covariance(matrices)
        self.active = rows
        self.drift = mean
        self.metric = inverse_root(cov)
        self.mean = 0
        prior = spread * 0.001
        self.fit_scale = np.sqrt(prior / 16) * root.T @ self.modes.T / SCALE
        fit = self.fit[:-2].copy()
        fit[rows] = self.metric @ (fit[rows] - fit[rows].mean(axis=0))
        self.fit = np.vstack([fit, self.fit_scale])

    def residual_metric(self, weight):
        w = weight[:, self.active]
        adjusted = w - w.mean(axis=1, keepdims=True) - w.sum(axis=1, keepdims=True) * self.drift
        weight[:, self.active] = adjusted @ self.metric.T
        return weight


def settings(seed):
    cfg = parameters(4101)
    wide = seed in (4213, 4214)
    cfg.update(
        seed=seed,
        branch=(seed - 4211) % 2,
        part=0,
        workers=1,
        block=18000,
        budget_s=240,
        radius=0.078 if wide else 0.069,
        spread=160 if wide else 230,
        target=BEST - 2e-10 if wide else SUPPORT + 8e-10,
        trust=1950 if wide else 1500,
        limit=240000,
        pad=0.0038,
        reuse=1300,
        method="Conditional covariance search",
        hypothesis="Whitening the conditional displacements recovers a smaller solution.",
        metric="centered second moments",
        spread_unit="0.001 slack",
    )
    return cfg


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("seed", type=int, choices=range(4211, 4215))
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    run(
        args.out or RUNS / f"r42d_s{args.seed}",
        settings(args.seed),
        extra=[HERE / "metric42.py", Path("experiments/r40/volume40.py")],
        model=Metric,
    )
