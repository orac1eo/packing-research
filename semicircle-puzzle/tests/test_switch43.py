"""Check the orientation convention, involution and interval arithmetic."""

import numpy as np
import pytest


@pytest.fixture
def model(monkeypatch):
    monkeypatch.syspath_prepend("experiments")
    monkeypatch.syspath_prepend("experiments/r43b")
    import proof43
    import sweep43

    return proof43, sweep43


def test_interval_vertex_and_endpoints(model):
    proof, _ = model
    # Exactly zero at an interior vertex, despite both endpoints being positive.
    assert not proof.positive(4, -4, 1, 0, 0)
    assert not proof.positive(4, -4, 0, 0, 0)
    assert proof.positive(4, -4, 2, 0, 0)
    assert proof.positive(-1, 0, 2, -1, 0)
    assert not proof.positive(-1, 0, 1, -1, 0)
    assert proof.positive(0, -3, 1, 0, 2)


def test_both_charts(model):
    proof, _ = model
    s = proof.S
    body = (0, 0, s, 0)
    q = (s // 2, 0)
    assert proof.inside(body, q, proof.BALL, 1, -1, 2)
    assert not proof.inside(body, q, proof.BALL, -1, -1, 2)
    assert not proof.inside(body, q, proof.BALL, 1, 0, 0)
    assert not proof.inside(body, q, s // 2, 1, 0, 2)


def test_switch_and_complement_are_congruent(model):
    _, sweep = model
    z = sweep.load(sweep.SOURCES["12"])
    alpha = np.arctan2(z[6, 1], z[6, 0])
    p = sweep.reflected(z, alpha)
    back = sweep.reflected(p, alpha)
    np.testing.assert_allclose(back, z, atol=3e-15, rtol=0)
    parts = sweep.groups(sweep.graph(sweep.distances(z, alpha), 0.0))
    assert len(parts) == 2 and parts[0] == [3, 6, 8]
    left, right = z.copy(), z.copy()
    left[parts[0]] = p[parts[0]]
    right[parts[1]] = p[parts[1]]
    np.testing.assert_allclose(sweep.reflected(left, alpha), right, atol=3e-15, rtol=0)
