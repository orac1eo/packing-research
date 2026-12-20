"""Share a reduced basis between nearby angles, and factor each rotation once."""

import ctypes
from pathlib import Path

import numpy as np
from free26 import LIFT, D, Released, enumerate_ball
from project import library, unimodular
from tilts import chords

CPP = Path("experiments/r27/cuts.cpp")


PACKED = Path("experiments/r27/packed.cpp")


def separated(T, goal, G, room, radius, limit, source=CPP):
    variance = np.zeros_like(G.T)
    variance[1:] = np.cumsum(G.T[:-1] ** 2, axis=0)
    args = (T, goal, G.T, variance, room)
    shapes = ((D, D), (D,), (D, 85), (D, 85), (85,))
    if any(
        x.shape != shape or not np.isfinite(x).all() for x, shape in zip(args, shapes, strict=True)
    ):
        raise ValueError("Unexpected wall dimensions or nonfinite input")
    out = np.empty((512, D))
    nodes = ctypes.c_int()
    n = library(source)(
        *[np.ascontiguousarray(x, dtype=float) for x in args],
        limit,
        len(out),
        radius,
        out,
        ctypes.byref(nodes),
    )
    return out[:n], nodes.value


class Window(Released):
    def __init__(self, p, reg, extra=False):
        super().__init__(p, reg)
        self.extra = extra
        self.cache = {}
        self.turns = {}
        self.reductions = 0
        self.flat = chords(p, 0, 3)

    def rotation(self, angle: int):
        sign = angle >= 0
        if sign in self.turns and self.turns[sign][0] == angle:
            return self.turns[sign][1]
        c, s = np.cos(angle * 1e-6), np.sin(angle * 1e-6)
        turn = np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])
        raw = (self.g.p * 1e6) @ turn
        raw[:, 2] += angle
        if abs(raw[:, 2]).max() > 3141500:
            return None
        M = (turn @ LIFT.reshape(15, 3, D)).reshape(45, D)
        B = self.fit @ M
        if sign not in self.cache or abs(angle - self.cache[sign][0]) > 350:
            self.cache[sign] = (angle, unimodular(B))
            self.reductions += 1
        U = self.cache[sign][1]
        Q, T = np.linalg.qr(B @ U)
        J = Q[:41] / self.w[:, None]
        wall = self.g.dual @ J[30:]
        factor = raw, turn, M, U, Q, T, J, wall, np.maximum(1e-12, np.linalg.norm(wall, axis=1))
        self.turns[sign] = (angle, factor)
        return factor

    def search(self, angle, tilt, target, radius, limit, mean, second=0):
        factor = self.rotation(angle)
        if factor is None:
            return None, 0, 0
        raw, turn, M, U, Q, T, J, wall, norm = factor
        base = np.rint(raw)
        base[3, 2] += tilt
        base[8, 2] += second
        x = ((base - raw) @ turn.T).ravel()
        rhs = self.g.b - self.g.A @ x
        rhs[30:] += (target - self.g.radius) * 1e6
        if tilt:
            a, b = self.flat
            rhs[0] = min(b - a @ x)
        goal = Q.T @ np.concatenate((self.P @ (self.w * rhs - mean), -self.reg * x))
        bias = rhs - J @ goal
        slack = self.g.dual @ bias[30:]
        order = np.argsort(slack / norm)
        keep = order if self.extra else order[:10]
        room = np.concatenate((bias[:30] + 0.003, slack[keep] + 0.0002))
        G = np.vstack((J[:30], wall[keep]))
        if self.extra:
            kernel = PACKED if self.extra == "packed" else CPP
            h, n = separated(T, goal, G, room, radius, limit, kernel)
        else:
            h, n = enumerate_ball(T, goal, G, room, radius, limit)
        if not len(h):
            return np.empty((0, 15, 3)), n, 0
        shifts = h @ U.T
        change = shifts @ M.T
        ok = ((rhs[30:] - change @ self.g.A[30:].T) @ self.g.dual.T).min(axis=1) >= -0.0002
        return (base.ravel() + shifts[ok] @ LIFT.T).reshape(-1, 15, 3) / 1e6, n, len(h)
