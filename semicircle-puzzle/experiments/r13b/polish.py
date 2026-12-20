import time

import numpy as np
from integer import excess, unpack
from scipy.optimize import minimize


def solve(R, x):
    def constraints(x):
        a, d = unpack(x, R)
        k = np.array([0, 9, 10, 12, 13, 14])
        d, a = d[k], a[k]
        r = np.r_[
            np.linspace(0.39, R, 150),
            1 - d[-2],
            np.sqrt(d * d + 1 - 2 * d * np.sin(a)),
            np.sqrt(d * d + 1 + 2 * d * np.sin(a)),
            d[:-2] - 1,
            d[-1] + 1,
            -d[2:4] * np.cos(a[2:4]),
        ]
        return np.r_[
            -excess(x, R, r[:, None]) - 0.006, d[-1] * np.cos(a[-1]) + d[-2] * np.cos(a[-2]) - 0.002
        ]

    bd = (
        [(0.5, 1.4)] * 2
        + [(2, np.pi)] * 2
        + [(1.57, np.pi), (0, 1.57)]
        + [(1.001, R - 1)] * 2
        + [(0.001, 0.999)] * 2
    )
    opt = minimize(
        lambda x: 0,
        x,
        bounds=bd,
        constraints=[{"type": "ineq", "fun": constraints}],
        method="SLSQP",
        options={"maxiter": 55, "ftol": 1e-7},
    )
    x = opt.x
    grid = np.linspace(0.001, R, 50000)
    val = excess(x, R, grid[:, None])
    print(
        R,
        np.max(val),
        grid[np.argmax(val)],
        np.round(x, 5),
        opt.nit,
        time.process_time(),
        flush=True,
    )
    np.savetxt(f"/tmp/r13b_{R}polish2.txt", x)
    return x


if __name__ == "__main__":
    x = np.loadtxt("/tmp/r13b_2.87integer.txt")
    for R in (2.875, 2.870, 2.869, 2.868, 2.867, 2.866, 2.865):
        x = solve(R, x)
    x = np.loadtxt("/tmp/r13b_2.865polish2.txt")
    a, d = unpack(x, 2.865)
    keep = [0, 9, 10, 12, 13, 14]
    q = np.rint(np.stack((d[keep], np.cos(a[keep]), [9, 1, 2, 1, 1, 1]), axis=1) * 1e8).astype(int)
    np.savetxt("/tmp/r13b_integral.txt", q, fmt="%d")
