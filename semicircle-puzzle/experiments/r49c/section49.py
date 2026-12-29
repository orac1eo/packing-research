"""Factor a 27-variable shell after fixing two integer supporting centers."""

import ctypes
import subprocess
import tempfile
from functools import lru_cache
from pathlib import Path

import numpy as np
from batch41 import CPP, frames
from curved import SCALE
from paired import rotations
from project import unimodular
from support46 import FREE, TEMPLATE
from volume40 import EMBED

N = 27
WALL_COUNT = 4
ROWS = 30 + 5 * WALL_COUNT
CAP = 512
UNIT = 1e6


@lru_cache
def native():
    source = CPP.read_text()
    old = "Dim=31, Rows=85, Joint=40"
    assert source.count(old) == 1
    source = source.replace(old, f"Dim={N}, Rows={ROWS}, Joint=36")
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "section.so"
        subprocess.run(
            [
                "c++",
                "-O3",
                "-std=c++17",
                "-march=native",
                "-shared",
                "-fPIC",
                "-x",
                "c++",
                "-",
                "-o",
                path,
            ],
            input=source,
            text=True,
            check=True,
        )
        f = ctypes.CDLL(str(path)).batch
    a = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    b = np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS")
    f.argtypes = [ctypes.c_int] + [a] * 6 + [ctypes.c_int] * 2 + [ctypes.c_double] * 2 + [a, b, a]
    f.restype = ctypes.c_int
    return f


@lru_cache
def embed(i, j):
    if i >= j or i not in FREE or j not in FREE:
        raise ValueError("Expected two ordered distinct free walls")
    idx = (3 * TEMPLATE[[i, j], None] + np.arange(2)).ravel()
    cols = ~np.any(EMBED[idx], axis=0)
    assert cols.sum() == N
    return cols, EMBED[:, cols]


def tangent_cuts(g, i, j):
    # Five supporting half-planes for each remaining center. The radial
    # tangent at the reference is first, followed by +/- 95 and 240 steps.
    active = TEMPLATE[FREE[(FREE != i) & (FREE != j)]]
    normal = g.original[active, :2]
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    angles = np.array([0, 95, -95, 240, -240]) / (g.model.state.radius - 1)
    normals = normal @ rotations(angles)
    block = np.zeros((5, WALL_COUNT, 15, 3))
    block[:, np.arange(WALL_COUNT), active, :2] = normals
    return block.reshape(-1, 45)


def transforms(g, body, angles, fit, reuse):
    cache = g.double_section_cache
    u = np.empty((len(angles), N, N))
    for i, t in enumerate(angles):
        if body not in cache or abs(cache[body][0] - int(t)) > reuse:
            cache[body] = (int(t), unimodular(fit[i]))
            g.reductions += 1
        u[i] = cache[body][1]
    return u


def prepare(g, tasks, rows, reuse=2400):
    i, j = map(int, rows[0, 3:5])
    assert np.all(rows[:, 3:5] == [i, j])
    cols, lift = embed(i, j)
    base, x, mat = frames(g, tasks)
    mat = mat[:, :, cols]
    rot = rotations(tasks[:, 0].astype(float))
    for body, index in zip(TEMPLATE[[i, j]], [5, 7], strict=True):
        move = base[:, 1, :2] + rows[:, index : index + 2] - base[:, body, :2]
        base[:, body, :2] += move
        x[:, 3 * body : 3 * body + 2] += (move[:, None, :] @ rot.transpose(0, 2, 1))[:, 0]
    diff = base[:, 3, 2] - base[:, 0, 2]
    options = np.array([g.penalties[-1], g.penalties[1]])
    angle, cost = options[(diff > 0).astype(int), tasks[:, 10]].T
    x[:, 11] += angle - diff
    base[:, 3, 2] += angle - diff

    # Convert the exact supporting center from the signed print gauge
    # into the reference frame. The printed position of body 1 is fixed.
    origin = -g.original[1, :2] @ rot * UNIT
    center = ((rows[:, None, 10:12] - origin[:, None, :]) @ rot.transpose(0, 2, 1))[:, 0]
    radius = rows[:, 9]
    rhs = g.b - x @ g.a[:, :45].T - center @ g.a[:, 45:47].T
    rhs[:, 0] -= cost
    rhs[:, 30:] += radius[:, None] - g.model.state.radius * UNIT
    fit = g.fit @ mat
    if not hasattr(g, "double_section_cache"):
        g.double_section_cache = {}
    u = transforms(g, (i, j), tasks[:, 0], fit, reuse)
    q, r = np.linalg.qr(fit @ u)
    weight = rhs * g.w - g.mean
    y = np.column_stack((weight, -x @ g.fit_scale.T))
    z = (y[:, None, :] @ q)[:, 0]
    walls = tangent_cuts(g, i, j)
    motion = g.modes.T / SCALE
    active = np.vstack([g.a[:30, :45], walls, motion])
    grad = (active @ mat) @ u
    jac = np.linalg.solve(r.transpose(0, 2, 1), grad.transpose(0, 2, 1))
    rel = g.original.ravel()[None, :] * UNIT + x
    rel.reshape(-1, 15, 3)[:, :, :2] -= center[:, None, :]
    wall_rhs = radius[:, None] - UNIT - rel @ walls.T
    room = (
        np.column_stack((rhs[:, :30] + g.pad, wall_rhs + 2e-6))
        - (z[:, None, :] @ jac[:, :, :ROWS])[:, 0]
    )
    room[:, 0] += 0.004
    v = jac[:, :, ROWS:]
    center_mode = x @ motion.T + (z[:, None, :] @ v)[:, 0]
    modes = np.concatenate((v, center_mode[:, None, :]), axis=1)
    return (r, z, jac[:, :, :ROWS], room, modes, g.quad), (base, lift @ u)


def solve(args, window, trust, limit, offset=None):
    count = len(args[0])
    shapes = (
        (count, N, N),
        (count, N),
        (count, N, ROWS),
        (count, ROWS),
        (count, N + 1, 2),
        (30, 5),
    )
    assert 0 < count <= 1024
    for v, s in zip(args, shapes, strict=True):
        assert v.shape == s and np.isfinite(v).all()
    stats = np.zeros((count, 2), np.int32)
    hits = np.empty((count * CAP, N))
    reserve = (
        np.zeros(N) if offset is None else window**2 * np.maximum(0, np.arange(N) - offset) / N
    )
    n = native()(
        count,
        *[np.ascontiguousarray(v, float) for v in args],
        limit,
        CAP,
        window,
        trust / SCALE,
        hits,
        stats,
        reserve,
    )
    assert n == stats[:, 1].sum()
    return stats, hits[:n]


def decode(meta, stats, hits):
    base, transform = meta
    if not len(hits):
        return []
    i = np.repeat(np.arange(len(base)), stats[:, 1])
    shifts = (transform[i] @ hits[:, :, None]).reshape(-1, 15, 3)
    return list(zip(i.tolist(), (base[i] + shifts) / UNIT, strict=True))
