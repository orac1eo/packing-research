import time

import numpy as np
from scipy.optimize import linprog


def poses(R, n, m):
    d = np.linspace(0.001, R - 1, n)
    a = np.linspace(0, np.pi, m)
    a, d = map(np.ravel, np.meshgrid(a, d))
    s = np.linspace(0, 1, n)
    z = np.sqrt(R**2 - 1 + s * s) - s
    d = np.r_[0, d, z]
    c = np.r_[1, np.cos(a), -np.sqrt(1 - s * s)]
    return d, c


def widths(d, c, r):
    d, c = d[None, :], c[None, :]
    r = r[:, None]
    a = np.arccos(c)
    g = np.arccos(np.clip(d * c / r, -1, 1))
    with np.errstate(divide="ignore", invalid="ignore"):
        b = np.arccos(np.clip((r * r + d * d - 1) / (2 * r * d), -1, 1))
    b = np.where((d == 0) & (r == 1), np.pi, b)
    return np.maximum(0, np.minimum(np.minimum(2 * g, 2 * b), g + b - a)) + np.maximum(
        0, g + b + a - 2 * np.pi
    )


def solve(R, n, m, p):
    d, c = poses(R, n, m)
    r = np.linspace(0.00001, R, p + 1)[:-1]
    A = widths(d, c, r)
    res = linprog(-np.ones(len(d)), A, np.full(len(r), 2 * np.pi), method="highs-ds")
    keep = res.x > 1e-8
    w = np.stack([d[keep], c[keep], res.x[keep]], axis=1)
    print(
        R,
        n,
        m,
        p,
        "capacity",
        -res.fun,
        "support",
        sum(keep),
        "CPU",
        time.process_time(),
        flush=True,
    )
    return w


if __name__ == "__main__":
    for R in (2.8, 2.825, 2.85, 2.9):
        w = solve(R, 70, 21, 400)
        if R == 2.825:
            print(w[np.argsort(w[:, 2])[-8:]])
