"""Build one triangular system per printed core, shared by all requested tilts."""

import ctypes
import subprocess
import tempfile
from functools import lru_cache
from pathlib import Path

import numpy as np
from curved import SCALE
from paired import CORE, FIXED, rotations, sha256_file
from priority41 import HERE
from project import unimodular
from volume40 import EMBED

CPP = HERE / "batch.cpp"
CAP = 512
N = 31


@lru_cache
def native():
    cache = Path(".cache/semipack")
    cache.mkdir(exist_ok=True, parents=True)
    dest = cache / f"batch_{sha256_file(CPP)[:16]}.so"
    if not dest.exists():
        with tempfile.TemporaryDirectory(dir=cache) as tmp:
            obj = Path(tmp) / "batch.so"
            subprocess.run(
                ["c++", "-std=c++17", "-O3", "-march=native", "-shared", "-fPIC", CPP, "-o", obj],
                check=True,
            )
            obj.replace(dest)
    lib = ctypes.CDLL(str(dest.resolve())).batch
    ptr = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    num = ctypes.c_int
    lib.argtypes = (
        [num]
        + [ptr] * 6
        + [
            num,
            num,
            ctypes.c_double,
            ctypes.c_double,
            ptr,
            np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS"),
            ptr,
        ]
    )
    lib.restype = num
    return lib


def reserves(radius: float, prefix_offset: int | None) -> np.ndarray:
    """Unspent norm squared required at each level, indexed from the last decision."""
    if prefix_offset is None:
        return np.zeros(N)
    if not isinstance(prefix_offset, int) or prefix_offset < 0:
        raise ValueError("Expected a nonnegative integer offset")
    return radius**2 * np.maximum(0, np.arange(N) - min(prefix_offset, N)) / N


def solve(args, limit, radius, trust, prefix_offset=None):
    count = len(args[0])
    shapes = ((count, N, N), (count, N), (count, N, 85), (count, 85), (count, N + 1, 2), (30, 5))
    if not 0 < count <= 2048 or any(
        a.shape != s or not np.isfinite(a).all() for a, s in zip(args, shapes, strict=True)
    ):
        raise ValueError("Invalid batch dimensions or values")
    hits = np.empty((count * CAP, N))
    stats = np.empty((count, 2), dtype=np.int32)
    size = native()(
        count,
        *[np.ascontiguousarray(a, dtype=float) for a in args],
        limit,
        CAP,
        radius,
        trust / SCALE,
        hits,
        stats,
        reserves(radius, prefix_offset),
    )
    if size != stats[:, 1].sum() or (stats[:, 1] > CAP).any():
        raise RuntimeError("Invalid leaf accounting")
    return stats, hits[:size]


def frames(g, pool):
    p = g.original
    angle = pool[:, 0].astype(float)
    rot = rotations(angle)
    raw = np.empty((len(pool), 15, 3))
    raw[:, :, :2] = (p[:, :2] - p[1, :2]) @ rot * 1e6
    raw[:, :, 2] = ((p[:, 2] + angle[:, None] * 1e-6 + np.pi) % (2 * np.pi) - np.pi) * 1e6
    base = np.rint(raw)
    base[:, CORE, :2] = pool[:, 1:9].reshape(-1, 4, 2)
    base[:, 9, 2] = pool[:, 9]
    x = base - raw
    x[:, :, :2] = x[:, :, :2] @ rot.transpose(0, 2, 1)
    base[:, :, :2] += np.rint(p[1, :2] @ rot * 1e6)[:, None, :]
    turn = np.zeros((len(pool), 3, 3))
    turn[:, :2, :2] = rot
    turn[:, 2, 2] = 1
    mat = (turn[:, None] @ EMBED.reshape(15, 3, N)).reshape(-1, 45, N)
    return base, x.reshape(-1, 45), mat


def reductions(g, angles, b, reuse):
    transform = np.empty((len(angles), N, N))
    for i, angle in enumerate(angles):
        if g.last is None or abs(int(angle) - int(g.last[0])) > reuse:
            g.last = (angle,)
            g.transform = getattr(g, "reduce_basis", unimodular)(b[i])
            g.reductions += 1
        transform[i] = g.transform
    return transform


def prepare(g, tasks, target, reuse):
    """The first ten columns are the physical core. Column ten selects the tilt."""
    # Equal cores must be adjacent to share the factorization.
    start = np.r_[True, (tasks[1:, :10] != tasks[:-1, :10]).any(axis=1)]
    ids = np.cumsum(start) - 1
    pool = tasks[start, :10]
    base, x, mat = frames(g, pool)
    fit = g.fit @ mat
    u = reductions(g, pool[:, 0], fit, reuse)
    q, r = np.linalg.qr(fit @ u)
    # Recover all pair and wall derivatives, including weak angle couplings.
    motion = g.modes.T / SCALE
    partial = np.vstack((g.a[:, :45], motion)) @ mat @ u
    derivative = np.linalg.solve(r.transpose(0, 2, 1), partial.transpose(0, 2, 1))
    jac = derivative[:, :, :41]
    wall = jac[:, :, 30:] @ g.dual.T
    original = base[ids, 3, 2] - base[ids, 0, 2]
    options = np.array([g.penalties[-1], g.penalties[1]])
    difference, cost = options[(original > 0).astype(int), tasks[:, 10]].T
    delta = x[ids]
    step = difference - original
    delta[:, 11] += step
    rhs = g.b - delta @ g.a[:, :45].T
    rhs[:, 0] -= cost
    rhs[:, 30:] += (target - g.model.state.radius) * 1e6
    translation, _ = g.translations(rhs[:, FIXED])
    weight = (rhs - translation @ g.a[:, 45:47].T) * g.w - g.mean
    if hasattr(g, "residual_metric"):
        weight = g.residual_metric(weight)
    y = np.hstack((weight, -delta @ g.fit_scale.T))
    z = (y[:, None, :] @ q[ids])[:, 0]
    bias = rhs - (z[:, None, :] @ jac[ids])[:, 0]
    slack = bias[:, 30:] @ g.dual.T
    # Match the reference traversal: order wall rows using the first tilt.
    norm = np.maximum(1e-12, np.linalg.norm(wall, axis=1))
    order = np.argsort(slack[start] / norm, axis=1)
    grad = np.concatenate(
        (jac[:, :, :30], np.take_along_axis(wall, order[:, None, :], axis=2)), axis=2
    )
    room = np.hstack(
        (bias[:, :30] + g.pad, np.take_along_axis(slack, order[ids], axis=1) + 0.00065)
    )
    room[:, 0] += 0.004
    v = derivative[ids, :, 41:]
    center = delta @ motion.T + (z[:, None, :] @ v)[:, 0]
    modes = np.concatenate((v, center[:, None, :]), axis=1)
    return (r[ids], z, grad[ids], room, modes, g.quad), (base, u, ids, step)


def decode(metadata, stats, hits):
    if not len(hits):
        return []
    base, u, ids, steps = metadata
    tasks = np.repeat(np.arange(len(ids)), stats[:, 1])
    indices = ids[tasks]
    shift = (u[indices] @ hits[:, :, None])[:, :, 0] @ EMBED.T
    poses = base[indices] + shift.reshape(-1, 15, 3)
    poses[:, 3, 2] += steps[tasks]
    return list(zip(tasks.tolist(), poses / 1e6, strict=True))


def complete(g, tasks, cfg):
    args, meta = prepare(g, tasks, cfg["target"], cfg["reuse"])
    stats, hits = solve(args, cfg["limit"], cfg["radius"], cfg["trust"], cfg.get("prefix_offset"))
    return stats, decode(meta, stats, hits)
