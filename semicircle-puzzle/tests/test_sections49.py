"""Conditioned priority keys and contact channel independence."""

import sys
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def solvers(monkeypatch):
    for p in (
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
        "r42",
        "r43",
        "r44",
        "r45",
        "r45b",
        "r46",
        "r46b",
        "r48",
        "r48b",
        "r49",
    ):
        monkeypatch.syspath_prepend(str(Path("experiments") / p))
    monkeypatch.syspath_prepend(".cache/r14-geometry")
    pytest.importorskip("flint")
    previous = sys.modules.pop("alternate", None)
    try:
        import fixed49
        import pairs49

        yield fixed49, pairs49
    finally:
        sys.modules.pop("alternate", None)
        if previous is not None:
            sys.modules["alternate"] = previous


def test_complement_partition_and_grouping(solvers):
    fixed, _ = solvers
    old = np.array([[0, 0], [1, 2], [1, 3], [0, 4]])
    np.testing.assert_array_equal(fixed.missing(5, old, 1), [0, 1, 4])
    with pytest.raises(ValueError):
        fixed.missing(5, np.vstack((old, old[0])), 0)
    with pytest.raises(ValueError):
        fixed.missing(4, old, 0)
    data = np.zeros((5, 13))
    data[:, 0] = np.arange(5)
    data[:, 4] = [7, 4, 5, 7, 2]
    bank = np.arange(5)[::-1, None]
    blocks = list(fixed.batches(data, bank, fixed.missing(5, old, 1)))
    assert sorted(np.concatenate(blocks)) == [0, 1, 4]
    for block in blocks:
        assert np.ptp(data[block, 4]) == 0


def test_all_excess_pairs_have_equal_sum(solvers):
    _, pair = solvers
    fixed = [3, 4, 5, 7, 21, 23]
    rows, delta = pair.directions(fixed)
    assert len(set(map(tuple, rows))) == 435
    assert not set(rows.ravel()).intersection(fixed)
    np.testing.assert_allclose(delta.sum(axis=1), 0, atol=2e-15)
    np.testing.assert_array_equal((delta > 0).sum(axis=1), 2)
    np.testing.assert_allclose(delta[np.arange(435), rows[:, 0]], 1 - 2 / 30)
