"""Regression checks for joint pruning and prescribed supporting centers."""

import json

import numpy as np
import pytest


@pytest.fixture
def setup_paths(monkeypatch):
    for directory in (
        "experiments",
        "experiments/r14b",
        "experiments/r15",
        "experiments/r17b",
        "experiments/r19",
        "experiments/r21",
        ".cache/r14-geometry",
    ):
        monkeypatch.syspath_prepend(directory)
    pytest.importorskip("flint")


def test_joint_prunes_incompatible_rows(setup_paths):
    from compare import JOINT
    from project import explore

    tri = np.eye(32) * 4
    tri[[0, 29, 30, 31], [0, 29, 30, 31]] = 0.6
    rows = np.zeros((32, 32))
    rows[[1, 31], 0] = [1, -1]
    room = np.zeros(32)
    for gap in (-0.1, 0.0):
        room[[1, 31]] = gap
        args = tri, np.zeros(32), rows, room, 0.91, 5000
        old, nodes = explore(*args)
        new, visits = explore(*args, source=JOINT)
        np.testing.assert_array_equal(new, old)
        assert visits <= nodes < 5000
        if gap < 0:
            assert visits == 1 < nodes and not len(new)
        else:
            assert len(new) == 19


def test_fixed_support_preserves_grid_and_recovers_control(setup_paths):
    from bank21 import BASE, OFFSETS, OPTIONS, POOL, Displaced, FixedSupport

    model = FixedSupport(475, 0.008, 1020, 0, 0)
    anchor = np.load(POOL)[37611]
    grid = np.array([[p[k] for k in ("x", "y", "theta")] for p in json.loads(BASE.read_bytes())])
    base, _, _ = Displaced.fixed(model, anchor)
    delta = np.rint(grid * 1e6) - base
    offset = delta[5, :2] - delta[1, :2]
    shifts = np.array(json.loads(OFFSETS.read_bytes()))[:, :2]
    bank = np.load(OPTIONS)
    np.testing.assert_array_equal(bank[:, 7:9] - offset, shifts)
    for row in bank[:2]:
        fixed, _, D = model.fixed(row)
        np.testing.assert_array_equal(fixed[5, :2], base[5, :2] + row[7:9])
        assert not (D[15:17] @ model.lift).any()
    target = (2.948526931599013 - model.model.state.radius) * 1e6 + 0.0004
    trial = model.candidates(np.r_[anchor, offset], target, 0.079, 200000, 3)
    assert any(np.max(abs(y - grid)) < 1e-10 for _, _, _, ys in trial for y in ys)


def test_companion_projection_recovers_independent_cost(setup_paths):
    from blocks import BLOCKS
    from companions import CONTROL, COORDS, TARGET, Slices, linear_problem, solve

    assert set(sum(BLOCKS.values(), ())) == set(COORDS // 3)
    model = Slices(455, 0.008, 950)
    control = solve(linear_problem(model, CONTROL), (0, 0), "all")
    assert control["status"] == "optimal" and abs(control["cost"]) < 1e-8
    problem = linear_problem(model, float(TARGET))
    free = solve(problem, (1, 0), "continuous")
    assert free["cost"] == pytest.approx(1.0339183)
    assert solve(problem, (1, 0), "continuous", (0, 0))["status"] == "infeasible"
    fixed = solve(problem, (1, 0), "continuous", (1, 0))
    assert fixed["cost"] == pytest.approx(1.0622229)
