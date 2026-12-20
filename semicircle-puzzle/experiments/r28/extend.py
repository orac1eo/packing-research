"""Enumerate profiled integer cores using the full contact derivatives."""

from pathlib import Path

import numpy as np
from angles import PACKED, separated
from corner import Corner
from pose import FREE
from project import unimodular
from slices import THREE

BANK = Path("experiments/runs/r23c_bank/pool.npy")
ALTERNATE = Path("experiments/runs/r24a_bank/pool.npy")
CONTROL = 36445


class Extension(Corner):
    """Fit at the best fixed-wall translation and test all triples."""

    def __init__(self, shift, spread, mean, amplitude):
        super().__init__(spread, mean, amplitude, shift[0] - 450, shift[1] - 110)
        self.reductions = 0

    def setup(self, anchor, target, count, reuse):
        base, x, D = self.fixed(anchor)
        mat = D @ self.lift
        B = self.fit @ mat
        if self.last is None or abs(anchor[0] - self.last[0]) > reuse:
            self.transform = unimodular(B)
            self.last = anchor
            self.reductions += 1
        U = self.transform
        Q, R = np.linalg.qr(B @ U)
        # QR is used only for distance. Recover all constraint derivatives,
        # including small fixed-core angle couplings omitted by the fit.
        n = R.shape[0]
        T = np.eye(40)
        T[:n, :n] = R
        J = np.zeros((41, 40))
        J[:, :n] = np.linalg.solve(R.T, (self.a[:, :45] @ mat @ U).T).T
        W = self.dual @ J[30:]
        steps, prices = np.array(self.angles(base, count)).T
        X = x + steps[:, None] * D[:, THREE]
        rhs = self.b - X @ self.a[:, :45].T
        rhs[:, 30:] += (target - self.model.state.radius) * 1e6
        rhs[:, 0] -= prices
        fit = np.hstack((self.fit_rhs(rhs), -X @ self.fit_scale.T))
        z = np.zeros((count, 40))
        z[:, :n] = fit @ Q
        bias = rhs - z @ J.T
        slack = bias[:, 30:] @ self.dual.T
        order = np.argsort(slack[0] / np.maximum(1e-12, np.linalg.norm(W, axis=1)))
        G = np.vstack((J[:30], W[order]))
        room = np.hstack((bias[:, :30] + self.pad, slack[:, order] + 0.00065))
        room[:, 0] += 0.004
        return base, steps, T, z, G, room

    def candidates(self, anchor, target, radius, limit, count, reuse):
        base, steps, T, z, G, room = self.setup(anchor, target, count, reuse)
        for i, goal in enumerate(z):
            hits, n = separated(T, goal, G, room[i], radius, limit, PACKED)
            trials = np.tile(base, (len(hits), 1, 1))
            if len(hits):
                shifts = hits[:, : self.lift.shape[1]] @ self.transform.T @ self.lift.T
                trials.reshape(len(hits), 45)[:, FREE] += shifts
                trials[:, 3, 2] += steps[i]
            yield i, n, len(hits), trials / 1e6
