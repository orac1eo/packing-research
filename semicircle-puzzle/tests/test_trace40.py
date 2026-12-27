"""Check the support inequality and reconstructed branch path."""

import json
import sys
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def methods(monkeypatch):
    for suffix in (
        "",
        "r14b",
        "r15",
        "r17b",
        *(f"r{i}" for i in (19, 21, 23, 24, 25, 26, 27, 28, 29, 30, 35, 36, 37, 38, 39)),
        "r40a",
    ):
        monkeypatch.syspath_prepend("experiments/" + suffix)
    monkeypatch.syspath_prepend(".cache/r14-geometry")
    pytest.importorskip("flint")
    previous = sys.modules.pop("alternate", None)
    try:
        import support40
        import trace40

        yield trace40, support40
    finally:
        sys.modules.pop("alternate", None)
        if previous is not None:
            sys.modules["alternate"] = previous


def test_path_loses_two_real_supports(methods):
    t, _ = methods
    p = np.array(
        [
            [row[k] for k in ("x", "y", "theta")]
            for row in json.loads(Path("solutions/round15_official.json").read_bytes())
        ]
    )
    angle = 2137960
    g = t.engine.Released(1, 310, 0.76, 880)
    for args, (tilt, _, _, _, _) in t.capture(g, angle, t.LEADER):
        encoding = t.encode(g, angle, tilt, p)
        if encoding is None:
            continue
        z, off = encoding
        assert off == 1
        first, slack, _ = t.trace(args, z)
        assert t.rows(g, first["row"]) == [2, 5, 11]
        assert np.flatnonzero(slack < 0).tolist() == [61, 69]
        assert t.rows(g, t.trace(args, z, [69])[0]["row"]) == [0, 2, 11]
        assert t.trace(args, z, [61, 69])[0] is None
        return
    pytest.fail("Missing incumbent path")


def test_rebalanced_arc_and_endpoint_bound(methods):
    _, s = methods
    theta = 2 * np.pi * np.arange(3) / 3
    normals = np.stack([np.cos(theta), np.sin(theta)], axis=1)[None]
    radius = 3.0
    radii = np.array([[0.0, 1.0, 1.0]])
    origin = np.array([[0.17, 0.83]])
    points = (radius - radii)[:, :, None] * normals + origin[:, None, :]
    value, updated, dual = s.tangent(points, radii, normals, origin)
    np.testing.assert_allclose(updated, origin, atol=1e-12)
    np.testing.assert_allclose(value, radius, atol=1e-12)
    np.testing.assert_allclose(dual, 1 / 3, atol=1e-12)
    with pytest.raises(ValueError, match="outside"):
        s.tangent(points, radii, -normals, origin)


def test_negative_dual_is_ineligible(methods):
    _, s = methods
    points = np.array([[[1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]])
    value, _, dual = s.tangent(points, np.zeros((1, 3)), points, np.zeros((1, 2)))
    assert dual.min() < 0 and np.isneginf(value[0])
