import time

import numpy as np
from scipy.optimize import minimize


def unpack(x, R):
    a = np.r_[np.repeat(x[0], 9), x[1], x[2], x[2], x[3], x[4], x[5]]
    d = np.r_[np.full(10, R - 1), x[6], x[6], x[7], x[8], x[9]]
    return a, d


def excess(x, R, r):
    a, d = unpack(x, R)
    b = np.arccos(np.clip((r * r + d * d - 1) / (2 * r * d), -1, 1))
    g = np.arccos(np.clip(d * np.cos(a) / r, -1, 1))
    return (
        np.maximum(0, np.minimum(np.minimum(2 * g, 2 * b), g + b - a))
        + np.maximum(0, g + b + a - 2 * np.pi)
    ).sum(axis=1) - 2 * np.pi


def optimize(R, x=None):
    r = np.linspace(1e-6, R, 600)[:, None]
    if x is None:
        x = np.array([0.8, 0.95, 2.9, 3.0, 2.1, 1.1, 1.38, 1.35, 0.65, 0.55])
    bounds = (
        [(0.5, 1.4)] * 2
        + [(2, np.pi)] * 2
        + [(1.57, np.pi), (0, 1.57)]
        + [(1.001, R - 1)] * 2
        + [(0.001, 0.999)] * 2
    )
    for cutoff in [0.1, 0.03, 0.01]:
        f = lambda x, cutoff=cutoff: np.linalg.norm(np.maximum(0, excess(x, R, r) + cutoff), ord=4)
        opt = minimize(
            f,
            x,
            bounds=bounds,
            method="L-BFGS-B",
            options={"maxiter": 200, "ftol": 1e-9, "maxls": 25},
        )
        x = opt.x
        rr = np.linspace(1e-6, R, 10000)[:, None]
        q = excess(x, R, rr)
        print(
            R,
            cutoff,
            np.max(q),
            rr[np.argmax(q), 0],
            np.round(x, 5),
            opt.nit,
            time.process_time(),
            flush=True,
        )
    return x


if __name__ == "__main__":
    x = None
    for R in [2.91, 2.89, 2.87, 2.86]:
        x = optimize(R, x)
        np.savetxt(f"/tmp/r13b_{R}integer.txt", x)
