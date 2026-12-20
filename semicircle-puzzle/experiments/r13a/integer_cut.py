"""Probe rounded ring demands using integral counts of pieces."""

import time

import numpy as np
from fit import costs, grid, linprog

for radius in (2.837, 2.845):
    x, a = grid(radius, 80, 41)
    r = (np.arange(120) + 0.5) * radius / 120
    A = costs(x, a, r)
    start = time.process_time()
    lp = linprog(np.ones(A.shape[1]), -A, -np.ones(len(A)), method="highs-ds")
    print(radius, lp.fun, flush=True)
    # A ring holds fewer than n units of positive integer demand.
    # Charge ceil(n*width)-1 when this is positive, otherwise zero.
    constraints = [A]
    for step in range(8):
        maxima = []
        for n in range(3, 34):
            b = np.maximum(0, np.ceil(A * n - 1e-10) - 1)
            violate = lp.ineqlin.marginals @ b / (1 - n)
            j = violate.argmax()
            if violate[j] > 1.0000001:
                constraints.append(b[:, [j]] / (n - 1))
                maxima.append((violate[j], n, j))
        if not maxima:
            break
        bank = np.column_stack(constraints)
        lp = linprog(np.ones(bank.shape[1]), -bank, -np.ones(len(A)), method="highs-ds")
        print(step, lp.fun, max(maxima), time.process_time() - start, flush=True)
