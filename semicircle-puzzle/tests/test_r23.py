"""Validate the orientation ranking and fixed-support reductions."""

import json

import numpy as np
import pytest


@pytest.fixture
def research(monkeypatch):
    for path in (
        "experiments",
        "experiments/r14b",
        "experiments/r15",
        "experiments/r17b",
        "experiments/r19",
        "experiments/r21",
        "experiments/r23",
        ".cache/r14-geometry",
    ):
        monkeypatch.syspath_prepend(path)
    pytest.importorskip("flint")


def test_corner_prices_match_direct_lp(research):
    from corner import FIXED, Corner
    from rank23 import POOL, ROWS, TARGET, prices
    from scipy.optimize import linprog

    g = Corner(505, 0.0077, 940)
    pool = np.load(POOL)[[37611, 17, 86224, 150001]]
    for anchor, price in zip(pool, prices(g, pool), strict=True):
        base, x, _ = g.fixed(anchor)
        b = g.b - g.a[:, :45] @ x
        bound = b[30 + FIXED] + (TARGET - g.model.state.radius) * 1e6
        center = linprog(-g.weights @ g.N, g.N, bound, bounds=(None, None))
        assert center.success
        _, penalty = g.angles(base, 1)[0]
        expected = g.weights @ bound + center.fun + g.w[ROWS] @ b[ROWS] + g.w[0] * penalty
        assert abs(expected - price) < 1e-8


def test_control_survives_block_intersection(research):
    from directions import FixedSupport
    from join23 import BEST, POOL, project_keys
    from projection import BASE

    g = FixedSupport(430, 0.008, 820, 0, 0)
    anchor = np.r_[np.load(POOL)[37611], 20, 1]
    base, _, _ = g.fixed(anchor)
    grid = np.rint(
        np.array([[p[k] for k in ("x", "y", "theta")] for p in json.loads(BASE.read_bytes())]) * 1e6
    )
    delta = grid - base
    label_ids = [8, 12, 13, 14, 17, 30, 31, 32, 35, 36, 37, 38]
    common = tuple(delta.ravel()[label_ids].astype(int))
    target = (BEST - g.model.state.radius) * 1e6 + 0.0004
    tilt = delta[3, 2] - delta[0, 2]
    j = next(j for j, (t, _) in enumerate(g.angles(base, 3)) if t == tilt)
    for label in ("AB", "BC"):
        keys, limited = list(project_keys(g, anchor, target, label))[j]
        assert common in keys or limited


def test_support_strip_has_inward_grid_rounding(research):
    from nearby import BEST, POOL, Corner, strip
    from radius import triangle

    g = Corner(505, 0.0077, 940)
    for anchor in np.load(POOL)[[37611, 0, 3334]]:
        base = g.fixed(anchor)[0]
        offsets, slack = strip(base, BEST)
        assert np.all(slack >= 0) and np.all(slack < 1)
        for step in offsets[::60]:
            pts = base[[2, 5, 11], :2].copy()
            pts[1] += step
            r, _ = triangle(pts)
            assert float(r) < BEST
