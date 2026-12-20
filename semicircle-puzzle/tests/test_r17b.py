"""Check relaxed branching and recovery of the prior accepted angular frame."""

from itertools import product

import numpy as np
import pytest


def paths(monkeypatch):
    for directory in (
        "experiments",
        "experiments/r14b",
        "experiments/r15",
        "experiments/r17b",
        ".cache/r14-geometry",
    ):
        monkeypatch.syspath_prepend(directory)


def test_relaxed_inequalities(monkeypatch):
    paths(monkeypatch)
    pytest.importorskip("flint")
    from project import explore

    T = np.diag([4.0] * 29 + [1.0] * 3)
    T[29:, 29:] = [[1, 0.4, -0.23], [0, 1, 0.82], [0, 0, 1]]
    z = np.r_[np.zeros(29), 0.2, -0.1, 0.63]
    G = np.random.default_rng(17).normal(size=(32, 32))
    bias = np.linspace(1.3, 3.4, 32)
    out, _ = explore(T, z, G, bias, 2.5, 20000)
    oracle = set()
    for q in product(range(-7, 8), repeat=3):
        diff = T[:, -3:] @ q - z
        if np.linalg.norm(diff) <= 2.5 and min(bias - G @ diff) >= 0:
            oracle.add(q)
    assert len(oracle) > 1
    assert len(out) == len(oracle)
    assert set(map(tuple, out[:, -3:])) == oracle


def test_recover_previous_winner(monkeypatch):
    paths(monkeypatch)
    pytest.importorskip("flint")
    from pilot import BASE, PARAMS, POOL, Profile, reconstruct

    from semipack.io import read_candidate

    poses = np.array([[p[k] for k in ("x", "y", "theta")] for p in read_candidate(BASE)])
    row = np.load(POOL, mmap_mode="r")[37611]
    model = Profile(*PARAMS[0][:4])
    target = (2.948526931599013 - model.model.state.radius) * 1e6 + 0.0002
    b, U, hits, _, _ = model.solve(row, target, PARAMS[0][-1], 40000, 0)
    assert any(np.allclose(reconstruct(b, U, q), poses, rtol=0, atol=1e-13) for q in hits)
