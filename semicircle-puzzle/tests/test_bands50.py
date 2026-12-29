"""Accounting and grid-step units of the narrow support scan."""

import sys
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def modules(monkeypatch):
    for p in (
        "",
        "r14b",
        "r15",
        "r17b",
        "r19",
        "r21",
        *[f"r{i}" for i in range(23, 31)],
        *[f"r{i}" for i in range(35, 50)],
        "r45b",
        "r46b",
        "r48b",
        "r49c",
        "r50",
    ):
        monkeypatch.syspath_prepend(str(Path("experiments") / p))
    monkeypatch.syspath_prepend(".cache/r14-geometry")
    pytest.importorskip("flint")
    previous = sys.modules.pop("alternate", None)
    try:
        import runner50

        yield runner50
    finally:
        sys.modules.pop("alternate", None)
        if previous is not None:
            sys.modules["alternate"] = previous


def test_grouping_does_not_conflate_wall_pairs(modules):
    data = np.zeros((405, 15))
    data[:, 0] = np.arange(len(data))
    data[:, 3] = np.arange(len(data)) % 3
    data[:, 4] = 8
    order = np.roll(np.arange(len(data)), 4)
    bank = -np.arange(len(data))[:, None]
    blocks = list(modules.batches(data, bank, order, True))
    assert len(blocks) == 6
    np.testing.assert_array_equal(np.sort(np.concatenate(blocks)), np.arange(len(data)))
    for block in blocks:
        assert len(block) <= 128
        assert np.ptp(data[block, 3]) == 0
        assert np.all(np.diff(bank[block, 0]) >= 0)


def test_band_units_and_tilt_expansion(modules, monkeypatch):
    monkeypatch.setattr(modules, "Triangles", lambda *args: None)
    monkeypatch.setattr(modules, "Shell", lambda *args: None)

    def hit(_m, group, high, width):
        assert high == modules.SUPPORT + 5e-13
        assert width / 1e6 == 2e-12
        return (
            np.array([len(group) - 1]),
            np.array([[0, 3, 10]]),
            np.array([[3, 2, high * 1e6 - 1e-6, 11, 8]]),
            np.array([0.3]),
            None,
        )

    monkeypatch.setattr(modules, "sweep", hit)
    rows, n = modules.proposals(np.zeros((2401, 12)), 0, float("inf"))
    assert n == 2401 and rows.shape == (12, 13)
    np.testing.assert_array_equal(rows[:, 0], np.repeat([2399, 2400], 6))
    np.testing.assert_array_equal(rows[:, 1], np.tile(np.arange(6), 2))
    np.testing.assert_array_equal(rows[0, 2:7], [0, 3, 10, 3, 2])
    assert np.all(rows[:, 7] * 1e-6 < modules.SUPPORT)
    empty, n = modules.proposals(np.empty((0, 12)), 0, 0)
    assert n == 0 and empty.shape == (0, 13)


def test_branches_and_windows(modules):
    for i, arm in enumerate("abc"):
        for k in (0, 1):
            cfg = modules.settings(5001 + i * 10 + k)
            assert (cfg["branch"], cfg["arm"]) == (k, arm)
            assert (cfg["width"] is not None) == (arm == "c")
