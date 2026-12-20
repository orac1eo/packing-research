"""Verify nonlinear contact restoration, paired phases and saved ranking."""

import json
from pathlib import Path

import numpy as np
import pytest


def test_restore_and_gauge(monkeypatch):
    monkeypatch.syspath_prepend("experiments")
    from r14a import CAP, ContactPatches, displacement, make_model, mode_basis, restore, walls

    model = make_model()
    basis = mode_basis()
    base = model.state
    np.testing.assert_allclose(basis.T @ basis, np.eye(4), atol=1e-12)
    for mode in (2, 3):
        target = displacement(1402, 8, mode)
        fitted, steps = restore(model, basis, target)
        assert fitted is not None and 0 < steps < 8
        s = fitted.state
        delta = np.r_[(s.placements - base.placements).ravel(), s.radius - base.radius]
        np.testing.assert_allclose(basis.T @ delta, target, atol=1e-12)
        assert abs(delta[5]) < 1e-12
        assert np.max(np.abs(walls(s)[0] - s.radius)) < 1e-12
        areas = ContactPatches(s.placements, model.pairs, 1e-7).areas(s.placements)
        assert np.max(np.abs(areas - CAP)) < 1e-13


def test_matched_phase_groups_and_repeated_file(monkeypatch):
    monkeypatch.syspath_prepend("experiments")
    from r14a import BATCH, displacement, make_model, phases

    model = make_model()
    bank = np.arange(24)
    p = phases(model, 0.49, bank, 1402, 8)
    np.testing.assert_array_equal(displacement(1402, 8, 2)[:2], displacement(1402, 8, 3)[:2])
    angle = (p[:, 2] - 0.5) * 2 * np.pi
    theta = (model.state.placements[1, 2] - angle + np.pi) % (2 * np.pi) - np.pi
    np.testing.assert_allclose(theta * 1e6, np.rint(theta * 1e6), atol=1e-8, rtol=0)
    assert np.all(np.rint(theta[BATCH // 4 :] * 1e6) + 3141592 < 24)
    # Both models can land on exactly the same six-decimal file.
    records = []
    for mode in (2, 3):
        path = Path(f"experiments/runs/r14a_m{mode}_s1402/grid.jsonl")
        if not path.exists():
            pytest.skip("Archived checkpoints are absent")
        records.append(
            next(
                row
                for row in map(json.loads, path.read_text().splitlines())
                if row["block"] == 8 and row["index"] == 30628
            )
        )
    assert records[0]["sha256"] == records[1]["sha256"]
