"""Bounded enumeration in integer coordinates of the free bodies."""

import ctypes
import subprocess
import tempfile
from functools import lru_cache
from pathlib import Path

import numpy as np

from semipack.io import sha256_file

CPP = Path(__file__).with_name("assign.cpp")


@lru_cache
def kernel():
    lib = Path(".cache/semipack") / f"assignment_{sha256_file(CPP)[:16]}.so"
    lib.parent.mkdir(parents=True, exist_ok=True)
    if not lib.exists():
        with tempfile.NamedTemporaryFile(dir=lib.parent, delete=False) as f:
            path = Path(f.name)
        subprocess.run(
            ["c++", "-O3", "-std=c++17", "-fPIC", "-shared", CPP, "-o", path], check=True
        )
        path.replace(lib)
    k = ctypes.CDLL(str(lib.resolve())).run
    a = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    i, r = ctypes.c_int, ctypes.c_double
    k.argtypes = [a] * 6 + [i, i, r, r, i, a, ctypes.POINTER(i)]
    k.restype = i
    return k


def assign(T, z, e, J, dual, radius, cutoff, nodes=200000):
    args = [T, z, e, J.T, np.cumsum(J.T**2, axis=0) - J.T**2, dual]
    shapes = [(32, 32), (32,), (41,), (32, 41), (32, 41), (len(dual), 11)]
    if any(a.shape != s or not np.isfinite(a).all() for a, s in zip(args, shapes, strict=True)):
        raise ValueError("Bad contact data")
    out = np.empty((256, 33))
    visited = ctypes.c_int()
    size = kernel()(
        *[np.ascontiguousarray(a, dtype=float) for a in args],
        len(dual),
        nodes,
        radius,
        cutoff,
        len(out),
        out,
        ctypes.byref(visited),
    )
    return out[:size], visited.value
