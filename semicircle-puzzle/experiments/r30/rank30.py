"""Rank integer phases using the fitted poses of all free bodies."""

import argparse
import ctypes
import subprocess
import time
from pathlib import Path

import numpy as np
from _ledger import now_utc
from conflicts import BASE, TARGET, write_report
from corner import ACTIVE, FIXED
from extend import ALTERNATE, BANK, CONTROL, Extension
from pose import FREE
from project import unimodular
from rank23 import CORE, ROWS

from semipack.io import sha256_file

CPP = Path("experiments/r30/beam.cpp")
OUT = Path("experiments/runs/r30a_rank")
SETTINGS = ((450, 110), 470, 0.0075, 890)


def compile_beam():
    path = Path(".cache/semipack") / f"beam_{sha256_file(CPP)[:16]}.so"
    subprocess.run(
        [
            "c++",
            "-std=c++17",
            "-O3",
            "-march=native",
            "-fopenmp-simd",
            "-shared",
            "-fPIC",
            CPP,
            "-o",
            path,
        ],
        check=True,
    )
    f = ctypes.CDLL(str(path.resolve())).beam
    f.argtypes = [ctypes.c_int] + [np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")] * 5
    f.restype = None
    return f


def inputs(g, pool):
    p = g.model.state.placements
    t = g.original[1, 2] - pool[:, 0] * 1e-6
    c, s = np.cos(t), np.sin(t)
    R = np.stack((c, -s, s, c), axis=1).reshape(-1, 2, 2)

    def rotated(rows):
        q = np.empty((len(pool), 15, 3))
        q[:, :, :2] = (rows[:, :2] - rows[1, :2]) @ R * 1e6
        q[:, :, 2] = ((rows[:, 2] - t[:, None] + np.pi) % (2 * np.pi) - np.pi) * 1e6
        return q

    raw = rotated(p)
    base = np.rint(raw)
    ref = np.rint(rotated(g.original))
    codes = pool[:, 2:6].astype(int)
    base[:, CORE, :2] = ref[:, CORE, :2] + np.stack((codes // 5, codes % 5), axis=2) - 2
    base[:, 9, 2] = ref[:, 9, 2] + pool[:, 6]
    delta = base - raw
    delta[:, :, :2] = delta[:, :, :2] @ R.transpose(0, 2, 1)
    turn = np.zeros((len(pool), 3, 3))
    turn[:, :2, :2] = R
    turn[:, 2, 2] = 1
    return base, delta.reshape(-1, 45), turn


def batch(g, anchors, U, beam):
    base, x, turn = inputs(g, anchors)
    mat = (turn[:, None] @ g.lift45).reshape(-1, 45, 31)
    B = g.fit @ mat
    Q, T = np.linalg.qr(B @ U)
    scores = []
    for branch in range(2):
        d = base[:, 3, 2] - base[:, 0, 2]
        alt = np.where((d > 0)[:, None], g.penalties[1][branch], g.penalties[-1][branch])
        X = x.copy()
        X[:, 11] += alt[:, 0] - d
        rhs = g.b - X @ g.a[:, :45].T
        rhs[:, 30:] += (TARGET - g.model.state.radius) * 1e6
        rhs[:, 0] -= alt[:, 1]
        center, wall = g.translations(rhs[:, 30 + FIXED])
        price = wall + rhs[:, ROWS] @ g.w[ROWS] + alt[:, 1] * g.w[0]
        y = np.hstack((g.w * (rhs - center @ g.a[:, 45:47].T) - g.mean, -X @ g.fit_scale.T))
        z = (y[:, None, :] @ Q)[:, 0]
        active = Q[:, ACTIVE, :]
        bias = y[:, ACTIVE] + g.mean - (active @ z[:, :, None])[:, :, 0]
        out = np.empty((len(base), 3))
        args = [T, z, active.transpose(0, 2, 1), bias]
        if not np.isfinite(z).all() or active.shape != (len(base), 30, 31):
            raise ValueError("Unexpected reduced geometry")
        beam(len(base), *[np.ascontiguousarray(a, dtype=float) for a in args], out)
        scores.append(np.column_stack((price, out)))
    return np.stack(scores, axis=1)


def profile(pool, out, beam, start, cpu, reference):
    g = Extension(*SETTINGS)
    g.lift45 = (np.eye(45)[:, FREE] @ g.lift).reshape(15, 3, 31)
    order = np.argsort(pool[:, 0])
    angles = pool[order, 0]
    result = np.full((len(pool), 2, 4), np.inf)
    first = 0
    while first < len(pool) and time.process_time() - cpu < 325:
        last = np.searchsorted(angles, angles[first] + 1500)
        ids = order[first:last]
        _, _, D = g.fixed(pool[ids[len(ids) // 2]])
        U = unimodular(g.fit @ D @ g.lift)
        for i in range(0, len(ids), 512):
            idx = ids[i : i + 512]
            result[idx] = batch(g, pool[idx], U, beam)
        if first // 40000 < last // 40000:
            print(last, time.process_time() - cpu, flush=True)
        first = last
    if first < len(pool):
        raise TimeoutError(first)
    np.save(out / "scores.npy", result)
    price = result[:, :, 0]
    # A weighted distance, in microunits, plus the fixed-body cost.
    merit = price + 2 * np.sqrt(result[:, :, 1]) + 4 * np.sqrt(result[:, :, 3])
    ranks = {}
    for name, score in (("continuous", price), ("integer", merit)):
        ix = np.argsort(score.min(axis=1), kind="stable")
        np.save(out / f"{name}.npy", np.column_stack([ix, score.argmin(axis=1)[ix]]))
        ranks[name] = int(np.flatnonzero(ix == CONTROL)[0])
    write_report(
        out / "result.json",
        {
            "ranks": ranks,
            "size": int(first),
            "cases": reference,
            "wall_s": time.monotonic() - start,
            "cpu_s": time.process_time() - cpu,
            "hashes": {p.name: sha256_file(p) for p in out.glob("*.npy")},
        },
    )


def main(out):
    out.mkdir()
    files = [
        BASE,
        BANK,
        ALTERNATE,
        CPP,
        Path("experiments/r30/rank30.py"),
        Path("experiments/r28/extend.py"),
    ]
    write_report(
        out / "manifest.json",
        {
            "created_utc": now_utc(),
            "seed": "deterministic",
            "hypothesis": "Ranking by integer phase finds cheaper extensions",
            "shared": "A",
            "budget_cpu_s": 360,
            "settings": SETTINGS,
            "sources": {str(p): sha256_file(p) for p in files},
        },
    )
    start, cpu = time.monotonic(), time.process_time()
    beam = compile_beam()
    pool = np.vstack([np.load(BANK), np.load(ALTERNATE)])
    g = Extension(*SETTINGS)
    reference = []
    for index in [0, 100, CONTROL, len(pool) - 1]:
        anchor = pool[index]
        _, x, _ = g.fixed(anchor)
        _, delta, _ = inputs(g, anchor[None])
        assert np.allclose(x, delta[0], atol=1e-7)
        reference.append(index)
    profile(pool, out, beam, start, cpu, reference)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    main(parser.parse_args().out)
