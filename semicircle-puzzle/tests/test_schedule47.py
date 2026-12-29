"""Ranking diagnostics for support schedules and absolute branch membership."""

import sys
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def ranking(monkeypatch):
    for part in (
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
        "r47",
    ):
        monkeypatch.syspath_prepend(str(Path("experiments") / part))
    monkeypatch.syspath_prepend(".cache/r14-geometry")
    pytest.importorskip("flint")
    old = sys.modules.pop("alternate", None)
    try:
        import pilot47

        yield pilot47
    finally:
        sys.modules.pop("alternate", None)
        if old is not None:
            sys.modules["alternate"] = old


def test_band_order_and_distinct_tilts(ranking):
    priority = np.arange(24)[::-1]
    narrow, broad = np.array([18, 6]), np.array([6, 0, 18])
    tasks = ranking.band_schedule(priority, [narrow, broad])
    np.testing.assert_array_equal(tasks[:3], [18, 6, 0])
    assert len(tasks) == len(set(tasks)) == 18
    assert 2 not in tasks // 6
    assert np.all(np.diff(tasks[3:]) < 0)
    with pytest.raises(ValueError):
        ranking.band_schedule(priority, [np.array([1])])


def test_other_schedule_excludes_all_band_cores(ranking, monkeypatch, tmp_path):
    def save(name, entries):
        p = tmp_path / name
        np.save(p, entries)
        return p

    narrow = save("a.npy", [0, 6])
    broad = save("b.npy", [6, 12])
    prior = save("other.npy", [18, 22, 0])
    monkeypatch.setattr(ranking, "band_files", lambda k: [narrow, broad])
    monkeypatch.setattr(ranking, "visits", lambda k: [prior])
    order = np.arange(24)[::-1]
    actual = ranking.schedules(order, np.empty((4, 12)), {"branch": 0, "discrete": False})
    np.testing.assert_array_equal(actual, [23, 21, 20, 19])
