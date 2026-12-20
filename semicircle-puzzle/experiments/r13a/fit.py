"""Fit a weighted radial measure. The independent checker verifies every pose."""

import argparse
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

OUT = Path("experiments/runs/r13a_radial")


def costs(d, a, r):
    d, a = d[:, None], a[:, None]
    with np.errstate(divide="ignore", invalid="ignore"):
        b = np.arccos(np.clip((r * r + d * d - 1) / (2 * r * d), -1, 1))
    g = np.arccos(np.clip(d * np.cos(a) / r, -1, 1))
    return (
        np.maximum(0, np.minimum(np.minimum(2 * g, 2 * b), g + b - a))
        + np.maximum(0, g + b + a - 2 * np.pi)
    ) / (2 * np.pi)


def grid(radius, n, m):
    angle = np.linspace(0, np.pi, m)
    cap = np.sin(np.maximum(angle, np.pi / 2))
    limit = np.sqrt(radius**2 - 1 + cap**2) - cap
    d = np.linspace(1 / n, 1, n)[:, None] * limit
    return d.ravel(), np.broadcast_to(angle, d.shape).ravel()


def fit(radius, num):
    start = time.process_time()
    r = np.round((np.arange(num) + 0.5) * radius / num, 6)
    d, a = grid(radius, 50, 15)
    bank = costs(d, a, r)
    for iteration in range(16):
        result = linprog(np.ones(len(r)), -bank, -np.ones(len(bank)), method="highs-ds")
        w = result.x
        n = min(1600, 200 * (1 + iteration // 2))
        x, t = grid(radius, n, min(201, 41 + iteration * 20))
        values = np.concatenate(
            [costs(x[i : i + 2048], t[i : i + 2048], r) @ w for i in range(0, len(x), 2048)]
        )
        scale = sum(w) / min(values)
        print(
            radius,
            num,
            iteration,
            len(bank),
            sum(w),
            scale,
            time.process_time() - start,
            flush=True,
        )
        if iteration == 15 or (radius == 2.82 and scale < 14.985 and iteration >= 4):
            break
        # Keep one counterexample per distance band and orientation class.
        key = np.argsort(values)
        tag = (x * 200).astype(int) + 1000 * (t * 4).astype(int)
        keep = key[np.unique(tag[key], return_index=True)[1]]
        keep = keep[values[keep] < 0.9999999]
        bank = np.vstack([bank[result.ineqlin.residual < 1e-6], costs(x[keep], t[keep], r)])
    units = np.rint(w / sum(w) * 10**10).astype(np.int64)
    pairs = np.stack([np.rint(r * 1e6).astype(int), units], axis=1)
    file = OUT / f"weights_{round(radius * 1000000)}_{num}.txt"
    np.savetxt(file, pairs[units > 0], fmt="%d", header=f"{round(radius * 1000000)}", comments="")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("radius", type=float)
    parser.add_argument("num", type=int)
    args = parser.parse_args()
    fit(args.radius, args.num)
