"""Checked bindings for the canonical-pose projection pilot."""

from __future__ import annotations

import ctypes
import hashlib
import os
import subprocess
from functools import lru_cache
from pathlib import Path

import numpy as np

SOURCES = (Path(__file__).with_suffix(".cpp"), Path(__file__).with_name("grid_csp.cpp"))


@lru_cache(maxsize=1)
def kernel():
    digest = hashlib.sha256(b"".join(p.read_bytes() for p in SOURCES)).hexdigest()[:16]
    target = Path(".cache/semipack") / f"phases_{digest}.so"
    target.parent.mkdir(parents=True, exist_ok=True)
    if not target.exists():
        tmp = target.with_suffix(f".{os.getpid()}.tmp")
        subprocess.run(
            ["c++", "-O3", "-std=c++17", "-shared", "-fPIC", *SOURCES, "-o", tmp], check=True
        )
        tmp.replace(target)
    func = ctypes.CDLL(str(target.resolve())).project_block
    d = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    i = np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS")
    n = ctypes.c_int
    func.argtypes = [n, d, d, n, i, d, d, d, n, i, d, d, ctypes.c_double, n, i, d]
    func.restype = n
    return func


def checked(x, shape, dtype=np.float64):
    x = np.ascontiguousarray(x, dtype=dtype)
    if x.shape != shape or not np.isfinite(x).all():
        raise ValueError("Invalid projection array")
    return x


def project(model, sample, ceiling, nodes=128):
    count = len(sample)
    phases = checked(sample, (count, 3))
    m, nw = len(model.limit), len(model.wall_ids)
    edges = checked(model.edges, (m, 2), np.int32)
    ids = checked(model.wall_ids, (nw,), np.int32)
    if edges.min() < 0 or edges.max() >= 15 or ids.min() < 0 or ids.max() >= 15:
        raise ValueError("Out-of-range body index")
    hit = np.empty(count, dtype=np.int32)
    poses = np.empty((count, 15, 3))
    size = kernel()(
        count,
        phases,
        checked(model.state.placements, (15, 3)),
        m,
        edges,
        checked(model.left, (m, 3)),
        checked(model.right, (m, 3)),
        checked(model.limit, (m,)),
        nw,
        ids,
        checked(model.wall_grad, (nw, 3)),
        checked(model.wall_error, (nw,)),
        ceiling,
        nodes,
        hit,
        poses,
    )
    return hit[:size], poses[:size]
