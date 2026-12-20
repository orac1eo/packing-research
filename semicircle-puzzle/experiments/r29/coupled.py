"""Share a pair of soft coordinates across all contacts in the extension tree."""

import ctypes
from pathlib import Path

import numpy as np
from extend import Extension
from pose import FREE
from project import library
from slices import THREE
from stress29 import prices

CPP = Path("experiments/r29/curve.cpp")
N = 31
ROWS = 96


def envelopes(g):
    """Lower bounds on the fitted two-mode quadratics."""
    coef = g.coef[:, :30].T
    H = coef[:, [0, 1, 1, 2]].reshape(30, 2, 2)
    e, v = np.linalg.eigh(H)
    pad = g.pad.copy()
    pad[0] += 0.004
    tol = np.minimum(pad, 0.004 + abs(e).max(axis=1) * 24000)
    tol[0] = 0.007
    # Use the large and small signed eigenvalues with their directions.
    quadratic = np.column_stack((v[:, :, 1], e[:, 1], e[:, 0], pad, tol))
    rows = []
    for body in [13, 14]:
        for w, eig in prices(g, body):
            if eig.min() > 0:
                rows.append(w)
    # Couple opposite curvatures with nonnegative integer ratios.
    for a, b in (
        (11, 12),
        (20, 29),
        (20, 28),
        (11, 19),
        (12, 28),
        (25, 29),
        (1, 18),
        (10, 19),
        (9, 12),
        (11, 29),
        (20, 19),
    ):
        for ratio in [0.125, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0]:
            if np.linalg.eigvalsh(H[a] + ratio * H[b])[0] > 0:
                w = np.zeros(30)
                w[a], w[b] = 1, ratio
                rows.append(w / (1 + ratio))
                break
    return quadratic, np.array(rows[:9])


def search(T, z, G, room, quad, radius, limit):
    grad = np.ascontiguousarray(G.T)
    variance = np.zeros_like(grad)
    variance[1:] = np.cumsum(grad[:-1] ** 2, axis=0)
    if grad.shape != (N, ROWS) or quad.shape != (30, 6):
        raise ValueError("Unexpected constraint dimensions")
    matrix = np.ascontiguousarray(T[:N, :N])
    out = np.empty((512, N))
    for goal, bias in zip(z, room, strict=True):
        nodes = ctypes.c_int()
        rhs = np.concatenate((bias, quad.ravel()))
        if rhs.size != ROWS + 180 or goal.size < N:
            raise ValueError("Unexpected right side")
        count = library(CPP)(
            matrix,
            np.ascontiguousarray(goal[:N]),
            grad,
            variance,
            rhs,
            limit,
            len(out),
            radius,
            out,
            ctypes.byref(nodes),
        )
        yield out[:count], nodes.value


class Coupled(Extension):
    def __init__(self, *args, aggregate=True):
        super().__init__(*args)
        self.quad, self.combinations = envelopes(self)
        if not aggregate:
            self.combinations = self.combinations[:0]

    def system(self, anchor, target, count, reuse):
        base, steps, T, z, G, room = self.setup(anchor, target, count, reuse)
        _, x, D = self.fixed(anchor)
        X = x + steps[:, None] * D[:, THREE]
        K = self.modes[:, :2].T @ D @ self.lift @ self.transform
        modes = np.linalg.solve(T[:N, :N].T, K.T).T
        J = np.zeros((ROWS, N))
        J[:85] = G[:, :N]
        J[85:87] = -modes
        extended = np.ones((count, ROWS))
        extended[:, :85] = room
        extended[:, 85:87] = X @ self.modes[:, :2] + z[:, :N] @ modes.T
        sl = slice(87, 87 + len(self.combinations))
        J[sl] = self.combinations @ J[:30]
        extended[:, sl] = (room[:, :30] - self.quad[:, 4] + self.quad[:, 5]) @ self.combinations.T
        return base, steps, T, z, J, extended

    def candidates(self, anchor, target, radius, limit, count, reuse):
        base, steps, T, z, G, room = self.system(anchor, target, count, reuse)
        for i, (hits, n) in enumerate(search(T, z, G, room, self.quad, radius, limit)):
            trials = np.tile(base, (len(hits), 1, 1))
            if len(hits):
                trials.reshape(len(hits), 45)[:, FREE] += hits @ self.transform.T @ self.lift.T
                trials[:, 3, 2] += steps[i]
            yield i, n, len(hits), trials / 1e6
