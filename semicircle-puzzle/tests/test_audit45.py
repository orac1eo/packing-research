"""Independent geometric and projection checks for the R45 translation audit."""

import sys

import numpy as np
import pytest


@pytest.fixture
def polygon(monkeypatch):
    monkeypatch.syspath_prepend("experiments/r45b")
    from marginal45 import Polygon

    return Polygon


def test_mixed_wall_strata_and_first_moments(polygon):
    # In x,y <= 0, maximizing x+y gives the origin or one of the axes.
    # The two edge Jacobians are 1 and 2. Each contributing ray has
    # mean distance budget/31 from the origin under a 29th-power weight.
    region = polygon(np.eye(2), np.array([[-3, 1], [2, -2]]))
    s = np.array([0.12, 0.45, 1.0])
    one, two, shift = region.integrate(np.zeros((len(s), 2)), s)
    np.testing.assert_allclose(one, 3.0)
    np.testing.assert_array_equal(two, 0.0)
    np.testing.assert_allclose(shift, np.outer(s / 31, [1, -1]))


def test_two_free_walls_active(polygon):
    # The two coordinate half-planes from free walls can bind together.
    # Their determinant and both mixed edge determinants have magnitude one.
    region = polygon(np.eye(2), np.array([[1, 0], [0, 1], [-2, -2]]))
    one, two, shift = region.integrate(np.zeros((1, 2)), np.array([1.0]))
    np.testing.assert_allclose(one, 2.0)
    np.testing.assert_allclose(two, 1.0)
    np.testing.assert_allclose(shift, np.array([[-1, -1, 2]]) / 31)
    with pytest.raises(ValueError):
        region.integrate(np.zeros((1, 2)), np.zeros(1))


def test_parallel_wall_alternative_clips_one_ray(polygon):
    # Each free normal points outside the fixed domain. The extra
    # diagonal wall truncates the x=0 edge at y=-1/4, replacing its
    # continuation with x=1/4+y. Neither mixed cone on that edge contains c.
    fixed = np.array([[1, 0], [0, 1], [1, -1]])
    region = polygon(fixed, np.array([[-3, 1], [2, -2]]))
    one, two, _ = region.integrate(np.array([[0, 0, 0.25]]), np.array([1.0]))
    np.testing.assert_allclose(one, 3 - 0.75**30, atol=1e-13)
    np.testing.assert_array_equal(two, 0.0)


@pytest.fixture
def projected(monkeypatch):
    for folder in (
        "",
        "r14b",
        "r15",
        "r17b",
        "r19",
        "r21",
        "r23",
        "r24",
        "r25",
        "r26",
        "r27",
        "r28",
        "r29",
        "r30",
        "r35",
        "r36",
        "r37",
        "r38",
        "r39",
        "r40",
        "r41",
        "r45b",
    ):
        monkeypatch.syspath_prepend("experiments/" + folder)
    monkeypatch.syspath_prepend(".cache/r14-geometry")
    pytest.importorskip("flint")
    previous = sys.modules.pop("alternate", None)
    try:
        import projected45

        yield projected45
    finally:
        sys.modules.pop("alternate", None)
        if previous is not None:
            sys.modules["alternate"] = previous


def test_within_range_preserves_least_squares_solution(projected):
    rng = np.random.default_rng(45)
    a = rng.normal(size=(11, 7))
    b = rng.normal(size=11)
    transform = np.eye(11)
    transform[:9, :9] = projected.within(a, rng.normal(size=9), 0.5)
    fit = np.linalg.lstsq(a, b, rcond=None)[0]
    changed = np.linalg.lstsq(transform @ a, transform @ b, rcond=None)[0]
    np.testing.assert_allclose(fit, changed, atol=1e-12)
    np.testing.assert_allclose(np.linalg.eigvalsh(transform), [0.5] + [1] * 10, atol=1e-12)
    steps = rng.integers(-20, 20, size=(7, 50))
    residual = a @ (steps - fit[:, None])
    new = np.linalg.norm(transform @ residual, axis=0)
    assert np.all(new <= np.linalg.norm(residual, axis=0) + 1e-12)


def test_r41_missed_control_recovered(projected):
    from audit45 import pose, trial
    from pilot41 import RUNS, Shell, parameters

    path = RUNS / "r39c_complete/relaxed_0.json"
    p = pose(path)
    cfg = parameters(4101)
    recovered = []
    for model in (Shell, projected.Projected):
        g = model(0, cfg["spread"], cfg["trust"])
        g.pad[:] = cfg["pad"]
        g.pad[g.fixed_pairs] = 0.00035
        q = trial(g, p, 2.9485271107639033 + 1e-9, cfg)
        assert not q["cap"] and q["recovered"] == q["predicted"]
        recovered.append(q["recovered"])
    assert recovered == [False, True]
