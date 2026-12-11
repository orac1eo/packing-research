"""Regression tests for the active containment branches in Round 6."""

from pathlib import Path
from runpy import run_path

import numpy as np
import pytest

from semipack.geometry import containment

EXPERIMENTS = Path(__file__).resolve().parents[1] / "experiments"


@pytest.fixture
def pilot(monkeypatch: pytest.MonkeyPatch) -> dict:
    monkeypatch.syspath_prepend(str(EXPERIMENTS))
    return run_path(str(EXPERIMENTS / "r6_area.py"))


def test_endpoint_swap_is_represented_in_linearized_radius(pilot: dict) -> None:
    placements = np.array([[-2.5, 5e-8, 0.0]])
    center = np.zeros(2)
    state = pilot["State"](placements, center, 3.0)
    rho, jacobian = pilot["containment_constraints"](state, 4e-6)
    assert len(rho) == 2
    assert np.argmax(rho) == 0

    step = np.array([2e-7, -1e-7, -4e-7, -1e-7, 2e-8, 0.0])
    predicted = rho + jacobian @ step
    assert np.argmax(predicted) == 1
    actual = containment(placements[:, :2] + step[:2], placements[:, 2] + step[2], step[3:5])
    np.testing.assert_allclose(predicted.max(), actual[0], atol=1e-12, rtol=0.0)
    assert abs(predicted[0] - actual[0]) > 1e-7


def test_arc_row_includes_branch_entries_inside_trust_box(pilot: dict) -> None:
    placements = np.array([[-0.5e-6, 2.0, 0.0], [-1e-4, 2.0, 0.0], [0.1, 2.0, 0.0]])
    state = pilot["State"](placements, np.zeros(2), 3.0)
    rho, jacobian = pilot["containment_constraints"](state, 1e-6)
    assert len(rho) == 8
    np.testing.assert_allclose(rho[-2:], 1.0 + np.linalg.norm(placements[[0, 2], :2], axis=1))
    assert np.any(jacobian[-2, :2])
    assert np.any(jacobian[-1, 6:8])
    np.testing.assert_array_equal(jacobian[-2:, 3:6], 0.0)
