"""Compare pose search with direct enumeration and the original wall model."""

from itertools import product

import numpy as np
import pytest


def test_contact_pruning(monkeypatch):
    monkeypatch.syspath_prepend("experiments/r14b")
    from solver import assign

    # Only the last three coordinates can vary inside the search ball.
    T = np.diag([5.0] * 29 + [1.0] * 3)
    T[-3, -2] = 0.22
    z = np.r_[np.zeros(29), [0.1, -0.44, 0.37]]
    e = np.full(41, 0.3)
    J = np.zeros((41, 32))
    J[0, -3:] = [0.3, 0.7, -0.2]
    J[1, -3:] = [-0.6, 0.1, -0.8]
    J[30, -3:] = [0.4, -0.2, 0.3]
    dual = np.eye(11)[:2]
    hits, _ = assign(T, z, e, J, dual, 1.9, 0.18)
    expected = {}
    for q in product(range(-3, 4), repeat=3):
        diff = T[:, -3:] @ q - z
        slack = e - J @ diff
        cost = max(-dual @ slack[30:])
        if np.linalg.norm(diff) <= 1.9 and min(slack[:30]) >= 0 and cost < 0.18:
            expected[q] = cost
    assert len(expected) > 1
    assert len(hits) == len(expected)
    for hit in hits:
        assert hit[0] == pytest.approx(expected.pop(tuple(hit[-3:])))


def test_projected_center_cost(monkeypatch):
    monkeypatch.syspath_prepend(".cache/r14-geometry")
    monkeypatch.syspath_prepend("experiments")
    monkeypatch.syspath_prepend("experiments/r14b")
    pytest.importorskip("flint")
    from pose import Geometry

    g = Geometry()
    anchor = np.load("experiments/runs/r14c_s1422/pool.npy")[44]
    frame = g.frame(anchor, 0.535)
    base, x, D = frame
    assert base[1, 2] == anchor[0]
    _, U, T, z, e, J = g.system(frame, 0.4, 160, 0.009)
    q = np.arange(32) % 3 - 1
    direct = g.b - g.a[:, :45] @ (x + D @ U @ q)
    direct[30:] += 0.4
    projected = e - J @ (T @ q - z)
    np.testing.assert_allclose(projected[:30], direct[:30], atol=1e-9)
    np.testing.assert_allclose(g.dual @ projected[30:], g.dual @ direct[30:], atol=1e-9)
