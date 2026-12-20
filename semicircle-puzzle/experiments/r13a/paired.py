"""Couple angular occupancy at two radii through the common cyclic order."""

import time

import numpy as np
from fit import costs, grid, linprog


def reaches(r, d, a):
    beta = np.arccos(np.clip((r * r + d * d - 1) / (2 * r * d), -1, 1))
    gamma = np.arccos(np.clip(d * np.cos(a) / r, -1, 1))
    return np.minimum(beta, gamma + a), np.minimum(beta, gamma - a)


def paired(x, t, R):
    out = []
    meta = []
    for u in [R - 1, R - 0.95, R - 0.9]:
        inner = reaches(u, x, t)
        for v in [R - 0.7, R - 0.55, R - 0.4, R - 0.3]:
            outer = reaches(v, x, t)
            for offset in [0, 0.025, 0.05, 0.075, 0.1, 0.125, 0.15, 0.175]:
                use = (x <= u + 1e-12) & (t <= np.pi / 2) & (x >= v - 1 - 1e-12)
                value = sum(
                    np.maximum(np.minimum(i, j + offset), j - offset) for i, j in zip(inner, outer)
                )
                out.append(np.where(use, value, 0) / (2 * np.pi))
                meta.append((u, v, offset))
    return np.column_stack(out), np.array(meta)


def trial(radius, count):
    start = time.process_time()
    r = np.round((np.arange(count) + 0.5) * radius / count, 6)
    x, a = grid(radius, 80, 33)
    pair, info = paired(x, a, radius)
    design = np.column_stack([costs(x, a, r), pair])
    lp = linprog(np.ones(design.shape[1]), -design, -np.ones(len(x)), method="highs-ds")
    w = lp.x[len(r) :]
    print(
        radius,
        lp.fun,
        len(w[w > 0]),
        np.column_stack((info, w))[w > 0],
        time.process_time() - start,
        flush=True,
    )


if __name__ == "__main__":
    for rad in (2.833, 2.837, 2.84):
        trial(rad, 100)
