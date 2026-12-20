"""Verify the expanded representative bank, including wrap boundaries."""

from importlib import import_module
from pathlib import Path

import numpy as np


def test_expanded_representatives_preserve_physical_poses(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "experiments"))
    pilot = import_module("r12_strict")
    rows = np.array([[0.25, -1.5, np.pi - 1e-9], [1.1, 2.5, -np.pi + 1e-9]])
    sample = np.array([[0, 0, 0], [0.25, 0.5, 0.5], [0.8, 0.5, 0.927]])
    options, delta = pilot.expanded_bank(rows, sample, 32)
    assert options.shape == (3, 2, 32, 3)
    np.testing.assert_array_equal(options, np.rint(options))
    actual = options * pilot.MICRO
    targets = np.array(pilot.CONFIG["angle_error_targets_micro"])
    assert np.max(np.abs(delta[:, :, :, 2].reshape(3, 2, 4, 8) - targets)) < 0.09
    for i, (x, y, t) in enumerate(sample):
        angle = (2 * t - 1) * np.pi
        c, s = np.cos(angle), np.sin(angle)
        inverse = np.array([[c, s], [-s, c]])
        recovered = (actual[i, :, :, :2] - pilot.MICRO * (np.array([x, y]) - 0.5)) @ inverse
        np.testing.assert_allclose(
            recovered, rows[:, None, :2] + pilot.MICRO * delta[i, :, :, :2],
            atol=3e-15, rtol=0,
        )
        turns = (actual[i, :, :, 2] + angle - rows[:, None, 2] - pilot.MICRO * delta[i, :, :, 2]) / (
            2 * np.pi
        )
        np.testing.assert_allclose(turns, np.rint(turns), atol=3e-15, rtol=0)
