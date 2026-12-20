"""Coarse LP probe of splits by integer number of outer profiles."""

import time

import numpy as np
from fit import costs, grid
from scipy.optimize import linprog


def probe() -> None:
    start = time.process_time()
    radius, count = 2.836, 100
    r = np.round((np.arange(count) + 0.5) * 2.26 / count, 6)
    d, a = grid(radius, 38, 21)
    design = costs(d, a, r)
    cost = np.r_[np.ones(count), 0.0]
    unit = np.ones(len(d))
    lp = linprog(cost[:-1], -design, -unit, method="highs-ds")
    print("unconditional", lp.fun, time.process_time() - start, flush=True)
    for cutoff in [1.35, 1.5, 1.65, 1.75, 1.8]:
        for angle in [1.1, 1.35, 1.65, 1.95]:
            mask = ((d >= cutoff) & (a <= angle)).astype(float)
            k = int(-lp.ineqlin.marginals @ mask * 15 / lp.fun)
            targets = [k / 15 - mask, mask - (k + 1) / 15]
            values = [
                linprog(cost, np.column_stack([-design, target]), -unit, method="highs-ds").fun
                for target in targets
            ]
            print(cutoff, angle, k, *values, time.process_time() - start, flush=True)


if __name__ == "__main__":
    probe()
