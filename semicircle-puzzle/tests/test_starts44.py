"""Geometry regressions for the independent wall fans in round 44."""

import numpy as np
import pytest

from semipack.geometry import containment
from semipack.model import pack, unpack


@pytest.fixture
def starts(monkeypatch):
    monkeypatch.syspath_prepend("experiments/r44b")
    import starts44

    return starts44


def test_wall_support_includes_arc_and_endpoint_cases(starts):
    a = np.linspace(-4, 3, 1001)
    d = np.linspace(-np.pi, np.pi, len(a))
    p = starts.wall(a, d, 2.95)
    c = p + starts.CENTROID * starts.direction(a + d)
    np.testing.assert_allclose(
        c / np.linalg.norm(c, axis=1, keepdims=True), starts.direction(a), rtol=0, atol=1e-14
    )
    np.testing.assert_allclose(containment(p, a + d, np.zeros(2)), 2.95, rtol=0, atol=1e-14)


def test_fan_labels_and_distance_key(starts):
    rng = np.random.default_rng(7)
    for slot in range(8):
        x = starts.fan(rng, slot)
        p, t, radius = unpack(x)
        assert len(p) == 15
        n = 10 + slot % 2
        np.testing.assert_allclose(containment(p[:n], t[:n], np.zeros(2)), 2.95, rtol=0, atol=1e-14)
        idx = rng.permutation(15)
        y = pack([1, -2] + p[idx] * [1, -1], -t[idx], radius)
        np.testing.assert_allclose(starts.fingerprint(x), starts.fingerprint(y), atol=1e-14)
        saved = x.copy()
        moved = starts.mutate(rng, x)
        np.testing.assert_array_equal(x, saved)
        assert np.any(moved[:-1] != x[:-1])
