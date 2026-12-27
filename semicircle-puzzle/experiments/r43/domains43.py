"""Bound printed core changes by projecting an eleven-dimensional slack simplex."""

import ctypes
import subprocess
import tempfile
from functools import lru_cache
from pathlib import Path

import numpy as np
from paired import CORE, FIXED, rotations
from pilot41 import SUPPORT
from project import unimodular
from scipy.spatial import ConvexHull

HERE = Path("experiments/r43")
CPP = HERE / "enumerate.cpp"
N = 9
COORDS = [3 * i + d for i in CORE for d in (0, 1)] + [29, 45, 46]


def polytope(g, cap: float, pad: float):
    rows = g.fixed_pairs + FIXED
    a = g.a[np.ix_(rows, COORDS)]
    b = g.b[rows].copy()
    b[6:] += (SUPPORT - g.model.state.radius) * 1e6
    b[:6] += pad
    weights = g.w[rows]
    inv = np.linalg.inv(a)
    apex = (inv @ b)[:N]
    vertices = np.vstack((apex, apex - (cap * (inv / weights)[:N]).T))
    p = g.original
    raw = np.r_[(p[CORE, :2] - p[1, :2]).ravel(), p[9, 2]] * 1e6
    return raw, vertices


def turn(vertices, angle):
    v = vertices.copy()
    v[:, :8] = (vertices[:, :8].reshape(-1, 4, 2) @ rotations(angle)[0]).reshape(-1, 8)
    return v


def planes(vertices: np.ndarray, mid: float, width: float):
    """Outer prefix inequalities valid throughout one orientation bin."""
    v = turn(vertices, mid)
    basis = unimodular(v - v.mean(axis=0)).T
    inv = np.rint(np.linalg.inv(basis))
    assert np.array_equal(inv @ basis, np.eye(N))
    rotated = v @ basis.T
    # Any projection axis is valid if its support value is computed on all vertices.
    perp = v.copy()
    perp[:, 0:8:2] = -v[:, 1:8:2]
    perp[:, 1:8:2] = v[:, 0:8:2]
    perp[:, 8] = 0
    cosine = v.copy()
    cosine[:, 8] = 0
    chunks = []
    for k in range(1, N + 1):
        direct = np.eye(k)[-1:]
        axes = np.vstack((direct, -direct))
        if k > 1:
            extra = ConvexHull(rotated[:, :k], qhull_options="QJ").equations[:, :k]
            axes = np.vstack((axes, extra[abs(extra[:, -1]) > 1e-6]))
        axes = axes / abs(axes[:, -1:])
        axes = np.unique(axes.round(7), axis=0)
        normals = axes @ basis[:k]
        # The first-order term and cosine remainder cover rotation on either side.
        upper = (
            v @ normals.T + width * abs(perp @ normals.T) + 0.5 * width**2 * abs(cosine @ normals.T)
        )
        bounds = upper.max(axis=0) + 1e-7 * (1 + abs(normals).sum(axis=1))
        block = np.zeros((len(axes), N + 1))
        block[:, :k] = axes
        block[:, -1] = bounds
        chunks.append(block)
    offsets = np.cumsum([0] + [len(b) for b in chunks], dtype=np.int32)
    return basis.astype(np.int32), inv.astype(np.int32), np.vstack(chunks), offsets


@lru_cache
def native():
    with tempfile.TemporaryDirectory() as tmp:
        lib = Path(tmp) / "core.so"
        subprocess.run(
            ["c++", "-O3", "-march=native", "-std=c++17", "-shared", "-fPIC", CPP, "-o", lib],
            check=True,
        )
        fn = ctypes.CDLL(str(lib)).scan
    d = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    i = np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")
    n = np.ctypeslib.ndpointer(dtype=np.int64, flags="C_CONTIGUOUS")
    fn.argtypes = [ctypes.c_int, ctypes.c_int, d, i, i, d, i, i, ctypes.c_int, n]
    fn.restype = ctypes.c_int
    return fn


def scan(raw, vertices, lo: int, hi: int):
    params = planes(vertices, (lo + hi - 1) * 0.5, (hi - lo) * 0.5e-6)
    nodes = np.zeros(N, dtype=np.int64)
    result = np.empty((max(1000, 4 * (hi - lo)), N + 1), dtype=np.int32)
    count = native()(lo, hi, raw, *map(np.ascontiguousarray, params), result, len(result), nodes)
    if count >= len(result):
        raise OverflowError("Repeat with a smaller bin")
    return result[:count].copy(), nodes
