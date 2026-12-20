"""Check that linearized angular and translational errors match the submitted poses."""

from importlib import import_module
from pathlib import Path

import numpy as np
import pytest


@pytest.mark.parametrize("count", [24, 27])
def test_angle_choices_round_trip(monkeypatch, count):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "experiments"))
    grid = import_module("r9_angles")
    rows = np.array([[0.25, -1.5, np.pi - 1e-9], [1.1, 2.5, -np.pi + 1e-9]])
    sample = np.array([[0, 0, 0], [0.25, 0.5, 0.5], [0.8, 0.5, 0.927]])
    options, delta = grid.representatives(rows, sample, count)
    assert options.shape == (3, 2, count, 3)
    assert np.all(options == np.rint(options))
    actual = options * 1e-6
    for i, (x, y, t) in enumerate(sample):
        angle = (2 * t - 1) * np.pi
        c, s = np.cos(angle), np.sin(angle)
        inverse = np.array([[c, s], [-s, c]])
        recovered = (actual[i, :, :, :2] - 1e-6 * (np.array([x, y]) - 0.5)) @ inverse
        np.testing.assert_allclose(
            recovered, rows[:, None, :2] + 1e-6 * delta[i, :, :, :2], atol=3e-15, rtol=0
        )
        turns = (actual[i, :, :, 2] + angle - rows[:, None, 2] - 1e-6 * delta[i, :, :, 2]) / (
            2 * np.pi
        )
        np.testing.assert_allclose(turns, np.rint(turns), atol=1e-15, rtol=0)


def test_conditional_grid_matches_wrapped_poses(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "experiments"))
    grid = import_module("r10_conditional")
    rows = np.random.default_rng(88).normal(size=(15, 3))
    coeff = np.ones((15, 2))
    options, errors = grid.angle_grid(rows, np.full((1, 3), 0.5), coeff, grid.turn_table())
    assert options.shape == (1, 15, 32, 3)
    angles = options[0, :, :, 2] * 1e-6
    expected = rows[:, None, 2] + 1e-6 * errors[0, :, :, 2]
    np.testing.assert_allclose(np.cos(angles), np.cos(expected), rtol=0, atol=7e-15)


def test_both_parallel_contact_endpoints_are_active(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "experiments"))
    grid = import_module("r11_recheck")
    rows = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, np.pi]])
    pairs, left, right, limit = grid.strict_slopes(rows, grid.PairTable.upper(2))
    assert pairs.count == 2
    np.testing.assert_allclose(sorted(left[:, 2]), [-1, 1], atol=1e-10)
    np.testing.assert_allclose(left[:, 2] + right[:, 2], 0, atol=1e-10)
    assert np.all(limit < 0)
