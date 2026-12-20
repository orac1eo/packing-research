"""Positive combinations of contacts that eliminate one body's pose derivatives."""

import time
from itertools import combinations

import numpy as np
from extend import Extension


def prices(model, body):
    incident = np.where((model.model.edges == body).any(axis=1))[0]
    for ids in combinations(incident, 4):
        columns = model.a[list(ids), 3 * body : 3 * body + 3]
        _, _, V = np.linalg.svd(columns.T)
        coeff = V[-1]
        if min(coeff) * max(coeff) <= 0:
            continue
        w = np.zeros(30)
        w[list(ids)] = coeff / coeff.sum()
        q = model.coef[:, :30] @ w
        yield w, np.linalg.eigvalsh(q[[0, 1, 1, 2]].reshape(2, 2))


if __name__ == "__main__":
    t, cpu = time.monotonic(), time.process_time()
    g = Extension((450, 110), 500, 0.0077, 900)
    for i in (3, 7, 10, 12, 13, 14):
        for w, eig in prices(g, i):
            print(i, np.flatnonzero(w), w[w > 0], eig * 1e6, g.pad @ w)
    print(time.monotonic() - t, time.process_time() - cpu)
