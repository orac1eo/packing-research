"""Joint radial reflections with conflicts allowed between the two steps."""

import ctypes
import subprocess
import tempfile
from functools import lru_cache
from pathlib import Path

import numpy as np

from semipack.fast import pair_clearance_c

HERE = Path("experiments/r44")
CPP = HERE / "actions.cpp"
N = 15


def transform(z: np.ndarray, double_angle: float, reflect: bool) -> np.ndarray:
    """Reflect in half the argument, or rotate by the argument in radians."""
    c, s = np.cos(double_angle), np.sin(double_angle)
    sign = -1 if reflect else 1
    y = z.copy()
    y[:, :2] = z[:, :2] @ np.array([[c, s], [-sign * s, sign * c]])
    y[:, 2] = double_angle + sign * z[:, 2]
    return y


def apply(z, a, b, code):
    label = (code >> (2 * np.arange(N))) & 3
    mid = np.where((label & 1)[:, None], transform(z, a, True), z)
    final = np.where((label & 2)[:, None], transform(mid, b, True), mid)
    return mid, final


def gaps(z: np.ndarray) -> np.ndarray:
    return pair_clearance_c(z[:, :2], z[:, 2])[0]


def cross(z, y):
    pairs = np.triu_indices(2 * N, 1)
    all_gaps = np.zeros((2 * N, 2 * N))
    all_gaps[pairs] = gaps(np.vstack((z, y)))
    return all_gaps[:N, N:]


@lru_cache
def native():
    with tempfile.TemporaryDirectory() as tmp:
        so = Path(tmp) / "actions.so"
        subprocess.run(["c++", "-std=c++17", "-O3", "-shared", "-fPIC", CPP, "-o", so], check=True)
        fn = ctypes.CDLL(str(so)).minimize
    d = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    i = np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS")
    long = np.ctypeslib.ndpointer(np.int64, flags="C_CONTIGUOUS")
    fn.argtypes = [ctypes.c_int] * 3 + [ctypes.c_double, d, d, i, d, long]
    fn.restype = None
    return fn


def tables(z, n):
    return tuple(
        np.array([cross(z, transform(z, a, flip)) for a in np.arange(n) * (2 * np.pi / n)])
        for flip in (True, False)
    )


def solve(data, a: int, labels: int, cap: float):
    n = len(data[0])
    if (
        labels not in (2, 4)
        or not 0 <= a < n
        or any(x.shape != (n, N, N) for x in data)
        or len(data) != 2
    ):
        raise ValueError("Invalid action tables or dimension")
    m = 1 if labels == 2 else n
    code = np.empty(m, np.int32)
    score = np.empty(m)
    nodes = np.empty(m, np.int64)
    native()(n, a, labels, cap, *data, code, score, nodes)
    return code, score, nodes
