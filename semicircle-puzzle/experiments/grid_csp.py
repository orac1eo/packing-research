"""Compile and solve the bounded lattice assignment problem in one native call."""

from __future__ import annotations

import ctypes
import hashlib
import os
import shutil
import subprocess
from functools import lru_cache
from pathlib import Path

import numpy as np
from numpy.typing import ArrayLike, NDArray

SOURCE = Path(__file__).with_suffix(".cpp")
CACHE = SOURCE.resolve().parents[1] / ".cache" / "semipack"


@lru_cache(maxsize=1)
def _library() -> ctypes.CDLL:
    compiler = shutil.which(os.environ.get("CXX", "c++"))
    if compiler is None:
        raise RuntimeError("A C++17 compiler is required for the lattice assignment solver")
    digest = hashlib.sha256(SOURCE.read_bytes()).hexdigest()[:16]
    CACHE.mkdir(parents=True, exist_ok=True)
    target = CACHE / f"grid_csp_{digest}.so"
    if not target.exists():
        temporary = target.with_suffix(f".{os.getpid()}.tmp")
        try:
            subprocess.run(
                [compiler, "-O3", "-std=c++17", "-fPIC", "-shared", str(SOURCE),
                 "-o", str(temporary)],
                check=True, capture_output=True, text=True,
            )
            os.replace(temporary, target)
        finally:
            temporary.unlink(missing_ok=True)
    lib = ctypes.CDLL(str(target))
    doubles = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    integers = np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")
    lib.grid_csp_solve.argtypes = [
        ctypes.c_size_t, ctypes.c_int, ctypes.c_int, ctypes.c_int, doubles, integers,
        doubles, doubles, doubles, ctypes.c_int, integers,
    ]
    lib.grid_csp_solve.restype = None
    return lib


def solve(
    cost: ArrayLike,
    pairs: ArrayLike,
    left: ArrayLike,
    right: ArrayLike,
    limits: ArrayLike,
    max_nodes: int = 128,
) -> NDArray[np.int32]:
    """Minimize the maximum unary cost subject to additive edge constraints.

    The unary cost has shape (batch, shapes, choices), with at most 32 shapes
    and 32 choices. Costs greater than or equal to 1e6 are forbidden.
    The edge list has shape (edges, 2). Each chosen endpoint contributes its
    corresponding value from left/right (batch, edges, choices); their sum
    must be at most the edge's limit (edges,).
    The per-instance node budget may truncate the search. An infeasible or
    unresolved instance is returned as a row of -1; any returned assignment
    is feasible, and is optimal if the search finishes within its budget.
    """
    cost = np.ascontiguousarray(cost, dtype=np.float64)
    if cost.ndim != 3:
        raise ValueError("cost must have shape (batch, shapes, choices)")
    batch, n, k = cost.shape
    if not 1 <= n <= 32 or not 1 <= k <= 32:
        raise ValueError("The number of shapes and choices must each be between 1 and 32")
    pairs = np.asarray(pairs)
    if pairs.ndim != 2 or pairs.shape[1] != 2 or not np.issubdtype(pairs.dtype, np.integer):
        raise ValueError("pairs must have integer shape (edges, 2)")
    if np.any(pairs < 0) or np.any(pairs >= n) or np.any(pairs[:, 0] == pairs[:, 1]):
        raise ValueError("Each pair must join two distinct shapes present in cost")
    pairs = np.ascontiguousarray(pairs, dtype=np.int32)
    m = len(pairs)
    left = np.ascontiguousarray(left, dtype=np.float64)
    right = np.ascontiguousarray(right, dtype=np.float64)
    limits = np.ascontiguousarray(limits, dtype=np.float64)
    if left.shape != (batch, m, k) or right.shape != left.shape or limits.shape != (m,):
        raise ValueError("left/right must have shape (batch, edges, choices), limits (edges,)")
    if not np.isfinite(left).all() or not np.isfinite(right).all() or np.isnan(limits).any():
        raise ValueError("Pair contributions must be finite and limits must not be NaN")
    if not isinstance(max_nodes, (int, np.integer)) or not 0 <= max_nodes <= 2**31 - 1:
        raise ValueError("max_nodes must be a nonnegative 32-bit integer")
    result = np.empty((batch, n), dtype=np.int32)
    _library().grid_csp_solve(batch, n, k, m, cost, pairs, left, right, limits, max_nodes, result)
    return result
