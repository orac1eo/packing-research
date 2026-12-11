"""Optional compiled kernel, built on demand and called through ctypes.

The NumPy implementation in :mod:`semipack.geometry` and :mod:`semipack.model`
is the reference.  This module compiles `_kernel.c` with the system C compiler
and exposes the same augmented Lagrangian; :func:`augmented_lagrangian` uses it
when available.  Set `SEMIPACK_KERNEL=numpy` to force the reference path.
"""

from __future__ import annotations

import ctypes
import hashlib
import os
import shutil
import subprocess
from functools import lru_cache
from pathlib import Path

import numpy as np

from .geometry import PairTable
from .model import N_SHAPES, augmented_lagrangian_numpy

_HERE = Path(__file__).resolve().parent
_DOUBLE_P = ctypes.POINTER(ctypes.c_double)
_LONG_P = ctypes.POINTER(ctypes.c_long)


def _cache_dir() -> Path:
    override = os.environ.get("SEMIPACK_CACHE_DIR")
    if override:
        return Path(override)
    for parent in _HERE.parents:
        if (parent / "pyproject.toml").exists():
            return parent / ".cache" / "semipack"
    return Path.cwd() / ".cache" / "semipack"


def _compile() -> Path | None:
    """Compile the kernel if needed and return the shared-object path."""
    source = _HERE / "_kernel.c"
    compiler = shutil.which(os.environ.get("CC", "cc"))
    if not source.exists() or compiler is None:
        return None
    digest = hashlib.sha256(source.read_bytes()).hexdigest()[:12]
    out = _cache_dir() / f"kernel_{digest}.so"
    if out.exists():
        return out
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_name(f"{out.name}.{os.getpid()}.tmp")
    cmd = [compiler, "-O3", "-std=c11", "-fPIC", "-shared", "-o", str(tmp), str(source), "-lm"]
    try:
        subprocess.run(cmd, check=True, capture_output=True)
        os.replace(tmp, out)
    except (OSError, subprocess.CalledProcessError):
        tmp.unlink(missing_ok=True)
        return None
    return out


@lru_cache(maxsize=1)
def load_kernel() -> ctypes.CDLL | None:
    """Load the compiled kernel, or return None when it is unavailable."""
    if os.environ.get("SEMIPACK_KERNEL", "").lower() == "numpy":
        return None
    path = _compile()
    if path is None:
        return None
    try:
        lib = ctypes.CDLL(str(path))
    except OSError:
        return None
    lib.al_objective.argtypes = [
        ctypes.c_int, _DOUBLE_P, ctypes.c_double, _DOUBLE_P, _DOUBLE_P, _DOUBLE_P, _DOUBLE_P, _DOUBLE_P
    ]
    lib.al_objective.restype = ctypes.c_int
    lib.pair_clearance_all.argtypes = [ctypes.c_int] + [_DOUBLE_P] * 8
    lib.pair_clearance_all.restype = ctypes.c_int
    lib.candidate_clearance.argtypes = [ctypes.c_int, _DOUBLE_P, _DOUBLE_P, _DOUBLE_P, ctypes.c_int] + [
        ctypes.c_int, _DOUBLE_P, _DOUBLE_P, _DOUBLE_P, _DOUBLE_P
    ]
    lib.candidate_clearance.restype = ctypes.c_int
    lib.soft_relax.argtypes = [
        ctypes.c_int, _DOUBLE_P, _DOUBLE_P, ctypes.c_int, ctypes.c_int, ctypes.c_int, _DOUBLE_P, _LONG_P
    ]
    lib.soft_relax.restype = ctypes.c_int
    lib.al_polish.argtypes = [
        ctypes.c_int, _DOUBLE_P, ctypes.c_double, ctypes.c_int, ctypes.c_int, ctypes.c_int, _DOUBLE_P,
        ctypes.c_double, _LONG_P,
    ]
    lib.al_polish.restype = ctypes.c_int
    return lib


def _margin_array(margin: float | np.ndarray, count: int) -> np.ndarray:
    """Per-pair clearance margins as a contiguous array (a scalar is broadcast)."""
    if np.ndim(margin) == 0:
        return np.full(count, float(margin))
    if len(margin) != count:  # type: ignore[arg-type]
        raise ValueError("margin array length must equal the number of pairs")
    return np.ascontiguousarray(margin, dtype=np.float64)


def kernel_name() -> str:
    """`"c"` when the compiled kernel is in use, otherwise `"numpy"`."""
    return "c" if load_kernel() is not None else "numpy"


def augmented_lagrangian_c(
    x: np.ndarray,
    pairs: PairTable,
    mu: float,
    lam_pair: np.ndarray,
    lam_cont: np.ndarray,
    margin: float | np.ndarray,
    n: int = N_SHAPES,
) -> tuple[float, np.ndarray]:
    """Augmented Lagrangian and gradient using the compiled kernel."""
    lib = load_kernel()
    if lib is None:
        raise RuntimeError("compiled kernel unavailable")
    xs = np.ascontiguousarray(x, dtype=np.float64)
    lp = np.ascontiguousarray(lam_pair, dtype=np.float64)
    lc = np.ascontiguousarray(lam_cont, dtype=np.float64)
    grad = np.empty_like(xs)
    value = ctypes.c_double()
    mp = _margin_array(margin, len(lp))
    rc = lib.al_objective(
        n, xs.ctypes.data_as(_DOUBLE_P), mu, lp.ctypes.data_as(_DOUBLE_P), lc.ctypes.data_as(_DOUBLE_P),
        mp.ctypes.data_as(_DOUBLE_P), ctypes.byref(value), grad.ctypes.data_as(_DOUBLE_P),
    )
    if rc != 0:
        raise ValueError(f"kernel rejected n={n}")
    return float(value.value), grad


def pair_clearance_c(P: np.ndarray, TH: np.ndarray) -> tuple[np.ndarray, ...]:
    """Signed clearance, normals and angular derivatives of all pairs."""
    lib = load_kernel()
    if lib is None:
        raise RuntimeError("compiled kernel unavailable")
    n = len(P)
    m = n * (n - 1) // 2
    px = np.ascontiguousarray(P[:, 0], dtype=np.float64)
    py = np.ascontiguousarray(P[:, 1], dtype=np.float64)
    th = np.ascontiguousarray(TH, dtype=np.float64)
    out = [np.empty(m) for _ in range(5)]
    rc = lib.pair_clearance_all(
        n, px.ctypes.data_as(_DOUBLE_P), py.ctypes.data_as(_DOUBLE_P), th.ctypes.data_as(_DOUBLE_P),
        *(arr.ctypes.data_as(_DOUBLE_P) for arr in out),
    )
    if rc != 0:
        raise ValueError(f"kernel rejected n={n}")
    return tuple(out)


def candidate_clearance_c(
    P: np.ndarray, TH: np.ndarray, skip: int, cand_P: np.ndarray, cand_TH: np.ndarray
) -> np.ndarray:
    """Smallest clearance of every candidate placement against all shapes but `skip`."""
    lib = load_kernel()
    if lib is None:
        raise RuntimeError("compiled kernel unavailable")
    px = np.ascontiguousarray(P[:, 0], dtype=np.float64)
    py = np.ascontiguousarray(P[:, 1], dtype=np.float64)
    th = np.ascontiguousarray(TH, dtype=np.float64)
    cx = np.ascontiguousarray(cand_P[:, 0], dtype=np.float64)
    cy = np.ascontiguousarray(cand_P[:, 1], dtype=np.float64)
    ct = np.ascontiguousarray(cand_TH, dtype=np.float64)
    out = np.empty(len(cand_TH))
    rc = lib.candidate_clearance(
        len(P), px.ctypes.data_as(_DOUBLE_P), py.ctypes.data_as(_DOUBLE_P), th.ctypes.data_as(_DOUBLE_P), skip,
        len(cand_TH), cx.ctypes.data_as(_DOUBLE_P), cy.ctypes.data_as(_DOUBLE_P), ct.ctypes.data_as(_DOUBLE_P),
        out.ctypes.data_as(_DOUBLE_P),
    )
    if rc != 0:
        raise ValueError("kernel rejected the candidate batch")
    return out


def soft_relax_c(
    x: np.ndarray,
    schedule: tuple[float, ...],
    maxiter: int,
    margin: float | np.ndarray,
    memory: int = 12,
) -> tuple[np.ndarray, int]:
    """Penalty relaxation with the compiled L-BFGS; returns (state, evaluations)."""
    lib = load_kernel()
    if lib is None:
        raise RuntimeError("compiled kernel unavailable")
    xs = np.array(x, dtype=np.float64, copy=True)
    sched = np.ascontiguousarray(schedule, dtype=np.float64)
    n = (len(xs) - 1) // 3
    mp = _margin_array(margin, n * (n - 1) // 2)
    nfev = ctypes.c_long(0)
    rc = lib.soft_relax(
        n, xs.ctypes.data_as(_DOUBLE_P), sched.ctypes.data_as(_DOUBLE_P),
        len(sched), maxiter, memory, mp.ctypes.data_as(_DOUBLE_P), ctypes.byref(nfev),
    )
    if rc != 0:
        raise ValueError("kernel rejected the state size")
    return xs, int(nfev.value)


def al_polish_c(
    x: np.ndarray,
    mu: float,
    outer: int,
    maxiter: int,
    margin: float | np.ndarray,
    tol: float,
    memory: int = 12,
) -> tuple[np.ndarray, int]:
    """Augmented-Lagrangian polishing with the compiled L-BFGS."""
    lib = load_kernel()
    if lib is None:
        raise RuntimeError("compiled kernel unavailable")
    xs = np.array(x, dtype=np.float64, copy=True)
    n = (len(xs) - 1) // 3
    mp = _margin_array(margin, n * (n - 1) // 2)
    nfev = ctypes.c_long(0)
    rc = lib.al_polish(
        n, xs.ctypes.data_as(_DOUBLE_P), mu, outer, maxiter, memory, mp.ctypes.data_as(_DOUBLE_P), tol,
        ctypes.byref(nfev),
    )
    if rc != 0:
        raise ValueError("kernel rejected the state size")
    return xs, int(nfev.value)


def augmented_lagrangian(
    x: np.ndarray,
    pairs: PairTable,
    mu: float,
    lam_pair: np.ndarray,
    lam_cont: np.ndarray,
    margin: float,
    n: int = N_SHAPES,
) -> tuple[float, np.ndarray]:
    """Dispatch to the compiled kernel when available, else to NumPy."""
    if load_kernel() is not None:
        return augmented_lagrangian_c(x, pairs, mu, lam_pair, lam_cont, margin, n)
    return augmented_lagrangian_numpy(x, pairs, mu, lam_pair, lam_cont, margin, n)
