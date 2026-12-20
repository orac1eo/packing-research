"""Regression checks for batched orientation ranking and the integer beam."""

import numpy as np
import pytest


@pytest.fixture
def ranker(monkeypatch):
    for path in (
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
    ):
        monkeypatch.syspath_prepend("experiments/" + path)
    monkeypatch.syspath_prepend(".cache/r14-geometry")
    pytest.importorskip("flint")
    import rank30

    return rank30


def test_exact_orthogonal_beam(ranker):
    beam = ranker.compile_beam()
    T = np.tile(np.eye(31), (3, 1, 1))
    goal = np.random.default_rng(3001).uniform(-2, 2, (3, 31))
    out = np.zeros((3, 3))
    beam(3, T, goal, np.zeros((3, 31, 30)), np.ones((3, 30)), out)
    err = (goal - np.rint(goal)) ** 2
    assert np.allclose(out[:, 1], err.sum(axis=1))
    assert np.allclose(out[:, 2], out[:, 1])
    assert np.allclose(out[:, 0], err[:, 14:].sum(axis=1))


def test_batched_geometry(ranker):
    from rank23 import prices

    g = ranker.Extension(*ranker.SETTINGS)
    g.lift45 = (np.eye(45)[:, ranker.FREE] @ g.lift).reshape(15, 3, 31)
    pool = np.load(ranker.BANK, mmap_mode="r")[[3, 271, ranker.CONTROL]]
    _, x, R = ranker.inputs(g, pool)
    for idx, anchor in enumerate(pool):
        _, expected, D = g.fixed(anchor)
        assert np.allclose(x[idx], expected, atol=1e-7)
        assert np.allclose((R[idx] @ g.lift45).reshape(45, 31), D @ g.lift)
    scores = ranker.batch(g, pool, np.eye(31), ranker.compile_beam())
    assert np.allclose(scores[:, 0, 0], prices(g, pool), atol=1e-9)


def test_no_duplicate_rank_visits(ranker):
    from pilot30 import schedule

    rng = np.random.default_rng(3023)
    pool = rng.integers(-10, 10, (103, 7))
    ranking = np.column_stack((rng.permutation(103), rng.integers(0, 2, 103)))
    visits = list(schedule(pool, ranking, 12))
    assert sorted(row for _, row, _ in visits) == list(range(103))
    assert all(tuple(ranking[k]) == (row, tilt) for k, row, tilt in visits)
