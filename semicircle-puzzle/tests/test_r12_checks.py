"""Compare the projection paths and exercise the independent strict certificate."""

import json
from pathlib import Path

import numpy as np
import pytest


def test_native_projection_matches_reference(monkeypatch):
    monkeypatch.syspath_prepend("experiments")
    from r12_search import make_model, phase_batch, project

    model = make_model()
    phases = phase_batch(1211, 0, 128)
    expected, _, reference = model.project(phases, 27, 3.0)
    hit, poses = project(model, phases, 3.0, nodes=100)
    assert len(hit) > 0
    np.testing.assert_array_equal(hit, expected)
    np.testing.assert_allclose(poses, reference, atol=1e-15, rtol=0)
    assert np.all(np.abs(poses[:, :, 2]) < np.pi)


@pytest.mark.parametrize("case", ["strict", "continuous"])
def test_rational_certificates(monkeypatch, case):
    monkeypatch.syspath_prepend("experiments")
    from r12_certificate import CASES, RUN, verify

    raw = Path(f"solutions/round12_{case}.json").read_bytes()
    proof = json.loads((RUN / f"certificate_{case}.json").read_bytes())
    assert proof["radius"] == CASES[case][0]
    assert verify(raw, proof) == proof["gap_units_1e-15"] > 0
    with pytest.raises(ValueError, match="Containment"):
        verify(raw, proof | {"radius": "2.9"})
    proof["axes"][0] = [0, 0]
    with pytest.raises(ValueError, match="Separation"):
        verify(raw, proof)


def test_bounds_and_standings(monkeypatch):
    monkeypatch.syspath_prepend("experiments")
    from r12_bound_check import check_bounds
    from snapshot_leaderboard import annotate

    check_bounds()
    for when, rank in [("start", 9), ("end", 6)]:
        entries = json.loads(Path(f"experiments/leaderboard_r12_{when}.json").read_text())[
            "entries"
        ]
        annotate(entries)
        assert [e["rank"] for e in entries if e["ours"]] == [rank]
        entries[rank - 1]["created_at"] = None
        annotate(entries)
        assert not any(e["ours"] for e in entries)
