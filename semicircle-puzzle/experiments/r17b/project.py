"""Joint contact screening with quadratic slack recovery on two soft modes."""

import ctypes
import json
import subprocess
import tempfile
from functools import lru_cache
from pathlib import Path

from curvature import OUT, SHIFT
from flint import fmpz_mat
from search import Reference, np, sha256_file

CPP = Path("experiments/r17b/branch.cpp")
MOVING = np.array([2, 4, 5, 6, 7, 10])
PAIRS = np.delete(np.arange(30), [3, 4, 5, 7, 21, 23])
SIZE = 32


@lru_cache
def library(source=CPP):
    path = Path(".cache/semipack") / f"branch_{sha256_file(source)[:16]}.so"
    path.parent.mkdir(exist_ok=True, parents=True)
    if not path.exists():
        with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as f:
            tmp = Path(f.name)
        subprocess.run(
            [
                "c++",
                "-std=c++17",
                "-O3",
                "-march=native",
                "-fopenmp-simd",
                "-shared",
                "-fPIC",
                source,
                "-o",
                tmp,
            ],
            check=True,
        )
        tmp.replace(path)
    kernel = ctypes.CDLL(str(path.resolve())).poses
    a = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    i = ctypes.c_int
    kernel.argtypes = [a] * 5 + [i, i, ctypes.c_double, a, ctypes.POINTER(i)]
    kernel.restype = i
    return kernel


def explore(T, z, G, bias, radius, limit, *, source=CPP):
    variance = np.zeros_like(G.T)
    variance[1:] = np.cumsum(G.T[:-1] ** 2, axis=0)
    args = [T, z, G.T, variance, bias]
    for arr, shape in zip(args, [(32, 32), (32,), (32, 32), (32, 32), (32,)], strict=True):
        if arr.shape != shape or not np.isfinite(arr).all():
            raise ValueError("Invalid branch input")
    out = np.empty((512, 32))
    nodes = ctypes.c_int()
    count = library(source)(
        *[np.ascontiguousarray(a, dtype=float) for a in args],
        limit,
        len(out),
        radius,
        out,
        ctypes.byref(nodes),
    )
    return out[:count], nodes.value


def unimodular(B):
    _, transform = fmpz_mat(np.rint(1e10 * B.T).astype(np.int64).tolist()).lll(transform=True)
    return np.array(transform.tolist(), dtype=float).T


class Profile(Reference):
    shift = SHIFT

    def __init__(self, spread, twist, mean, amplitude):
        super().__init__(self.shift)
        self.coef = np.array(json.loads((OUT / "result.json").read_text())["coefficients"])[:, :41]
        self.reg = np.array([0.010 / spread, 0.010 / (0.70 * spread), 0.010 / twist])
        self.modes[:, 2] = np.eye(45)[11] - np.eye(45)[2]
        self.skew = self.eliminate * self.w
        self.fit = np.vstack([self.skew @ self.a[:, :45], self.reg[:, None] * self.modes.T])
        self.mean = mean
        # Allow nonlinear gains for a nominal ellipse in microunits.
        scaled = self.coef[:, :30] * np.array([1, 0.75, 0.75**2])[:, None]
        a, h, b = scaled
        eig = (a + b - np.hypot(a - b, 2 * h)) / 2
        self.pad = np.minimum(0.15, np.maximum(0, -eig) * amplitude**2) + 0.001
        self.pad[0] = 0.003
        self.pad[[11, 12, 19, 20, 28, 29]] += 0.004
        self.single = []
        count = (self.dual[:, MOVING] > 0).sum(axis=1)
        for j in MOVING:
            valid = (count == 1) & (self.dual[:, j] > 0)
            if np.any(valid):
                self.single.append(np.flatnonzero(valid))
        self.multi = np.flatnonzero(count == 2)
        self.last = None
        self.transform = None

    def solve(self, anchor, target, radius, limit, reuse):
        base, x, D = self.fixed(anchor)
        rhs = self.b - self.a[:, :45] @ x
        rhs[30:] += target
        B = self.fit @ D
        if self.last is None or abs(anchor[0] - self.last[0]) > reuse:
            self.transform = unimodular(B)
            self.last = anchor
        U = self.transform
        Q, T = np.linalg.qr(B @ U)
        z = Q.T @ np.r_[self.eliminate @ (self.w * rhs - self.mean), -self.reg * (self.modes.T @ x)]
        # An arbitrary center shift cancels against every balancing triple.
        J = Q[:41] / self.w[:, None]
        bias = rhs - J @ z
        w0 = self.dual @ bias[30:]
        wj = self.dual @ J[30:]
        score = w0 / np.maximum(1e-12, np.linalg.norm(wj, axis=1))
        keep = [v[score[v].argmin()] for v in self.single]
        keep.extend(self.multi[np.argsort(score[self.multi])[: 8 - len(keep)]])
        G = np.vstack([J[PAIRS], wj[keep]])
        free = np.r_[bias[PAIRS] + self.pad[PAIRS], w0[keep]]
        hits, n = explore(T, z, G, free, radius, limit)
        if not len(hits):
            return base, U, hits, n, 0
        k = hits @ U.T
        delta = x + k @ D.T
        a, b = delta @ self.modes[:, 0], delta @ self.modes[:, 1]
        # All wall inequalities and omitted pair rows return at this stage.
        corr = np.column_stack([a * a, 2 * a * b, b * b]) @ self.coef
        slack = rhs - k @ (self.a[:, :45] @ D).T - corr
        tol = np.minimum(self.pad, 0.001 + np.max(np.abs(corr[:, :30]), axis=1)[:, None] * 0.06)
        valid = (slack[:, :30] >= -tol).all(axis=1) & (
            (slack[:, 30:] @ self.dual.T).min(axis=1) >= -0.0005
        )
        return base, U, hits[valid], n, len(hits)
