"""LP proposals for the exact rational orbit checker. Run from this directory."""

import numpy as np
from pilot import poses, widths
from scipy.optimize import linprog


def cap(r, d, c):
    r = r[:, None]
    a = np.arccos(c)
    g = np.arccos(np.clip(d * c / r, -1, 1))
    b = np.arccos(np.clip((r * r + d * d - 1) / (2 * r * d), -1, 1))
    big = np.sqrt(np.maximum(d * d - 1, 0))
    inside = (r[:-1] < big) & (r[1:] > big)
    b = np.where(inside, np.arccos(big / d), np.maximum(b[:-1], b[1:]))
    g = np.maximum(g[:-1], g[1:])
    return np.maximum(0, np.minimum(np.minimum(2 * g, 2 * b), g + b - a)) + np.maximum(
        0, g + b + a - 2 * np.pi
    )


def fit():
    d, c = poses(2.84, 70, 25)
    d, c = d[1:-70], c[1:-70]
    r = np.linspace(1e-5, 2.84, 401)[:-1]
    A = widths(d, c, r)
    res = linprog(-np.ones(len(d)), A, np.full(len(r), 2 * np.pi))
    keep = res.x > 1e-7
    d, c = np.round(d[keep], 12), np.round(c[keep], 12)
    R = 2.837
    d = np.round(np.minimum(R - 1, d), 8)
    c = np.round(c, 8)
    c[c == 0] = 1e-6
    r = np.arange(2838) / 1000
    r[0] = 1e-15
    A = cap(r, d, c)
    res = linprog(-np.ones(len(d)), A, np.full(len(r) - 1, 2 * np.pi), method="highs-ipm")
    w = res.x
    a = np.stack([d, c, w * 15 / sum(w)], axis=1)
    b = np.rint(a * 10**8).astype(int)
    b[np.argmax(b[:, 2]), 2] += 15 * 10**8 - sum(b[:, 2])
    np.savetxt("/tmp/r13b_fractional.txt", b[b[:, 2] > 0], fmt="%d")


if __name__ == "__main__":
    fit()
