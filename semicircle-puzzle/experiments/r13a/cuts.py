"""Fit a dual witness with additional cuts at disk and diameter tangencies."""

import time

import numpy as np
from fit import OUT, costs, grid, linprog


def special(radius, r):
    # d = r +/- 1 or d = 1 - r are the disk tangencies.
    d = np.unique(np.r_[np.abs(1 - r), r + 1, r, np.linspace(0.0001, radius - 1, 270)])
    d = d[d <= radius - 1]
    # At a positive cosine tangency a ring ceases to meet the half-plane.
    j, k = np.nonzero(d[:, None] >= r[None, :])
    a = np.arccos(r[k] / d[j])
    t = np.linspace(0, np.pi, 121)
    return np.r_[d[j], np.repeat(d, len(t))], np.r_[a, np.tile(t, len(d))]


def fit(radius, count, rounds=18):
    start = time.process_time()
    r = np.round((np.arange(count) + 0.5) * radius / count, 6)
    x, t = grid(radius, 110, 24)
    u, v = special(radius, r)
    base = costs(x, t, r)
    extra = costs(u, v, r)
    for step in range(rounds):
        lp = linprog(np.ones(len(r)), -base, -np.ones(len(base)), method="highs-ds")
        w = lp.x
        n = 80 + step * 15
        x, t = grid(radius, n, 48 + step * 4)
        bank = np.vstack([extra, costs(x, t, r)])
        values = bank @ w
        print(
            step, len(base), sum(w), sum(w) / min(values), time.process_time() - start, flush=True
        )
        if (
            step >= 7 and sum(w) / min(values) < (14.982 if radius <= 2.83 else 14.996)
        ) or step == rounds - 1:
            break
        # Pick the worst violating pose per cell to avoid nearly repeated cuts.
        tag = (np.r_[u, x] * 100).astype(int) + 500 * (np.r_[v, t] * 3).astype(int)
        key = np.argsort(values)
        keep = key[np.unique(tag[key], return_index=True)[1]]
        keep = keep[values[keep] < 0.9999999]
        base = np.vstack([base[lp.ineqlin.residual < 1e-5], bank[keep]])
        del bank
    units = np.rint(w / sum(w) * 10**10).astype(np.int64)
    pairs = np.stack([np.rint(r * 1e6).astype(int), units], axis=1)
    file = OUT / f"tangent_{round(radius * 1000000)}_{count}.txt"
    np.savetxt(file, pairs[units > 0], fmt="%d", header=f"{round(radius * 1000000)}", comments="")


if __name__ == "__main__":
    import sys

    if "--refine" in sys.argv:
        fit(2.833, 160, 35)
    else:
        fit(2.83, 120)
