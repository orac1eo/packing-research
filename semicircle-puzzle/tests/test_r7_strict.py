"""Check the strict-polish constraint signs and derivatives."""

from pathlib import Path
from runpy import run_path

import numpy as np
import pytest

from semipack.fast import kernel_name
from semipack.geometry import PairTable, containment, endpoints, pair_clearance
from semipack.model import N_SHAPES, pack

EXPERIMENTS = Path(__file__).resolve().parents[1] / "experiments"


def test_strict_polish_slacks_and_jacobian(monkeypatch: pytest.MonkeyPatch) -> None:
    if kernel_name() != "c":
        pytest.skip("Compiled kernel unavailable")
    monkeypatch.syspath_prepend(str(EXPERIMENTS))
    pilot = run_path(str(EXPERIMENTS / "r7_strict.py"))
    constraint = pilot["constraints"]
    rng = np.random.default_rng(93)
    points = rng.normal(size=(N_SHAPES, 2))
    angles = rng.uniform(-np.pi, np.pi, N_SHAPES)
    radius = 3.0
    margin = 2e-6
    state = pack(points, angles, radius)
    slacks, jac = constraint(state, margin)
    pairs = PairTable.upper(N_SHAPES)
    expected = np.concatenate([
        pair_clearance(points, angles, pairs) - margin,
        radius - containment(points, angles, np.zeros(2)),
        radius - np.linalg.norm(endpoints(points, angles), axis=1),
    ])
    np.testing.assert_allclose(slacks, expected, atol=1e-12)
    # The sampled pose is away from angular and containment branch switches.
    delta = rng.normal(size=state.shape)
    step = 1e-7
    finite_difference = (
        constraint(state + step * delta, margin)[0]
        - constraint(state - step * delta, margin)[0]
    ) / (2 * step)
    np.testing.assert_allclose(jac @ delta, finite_difference, rtol=1e-6, atol=1e-7)
