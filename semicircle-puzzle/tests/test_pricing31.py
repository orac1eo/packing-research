"""Regression tests for cap conversion and the signed-grid step audit."""

import json
from pathlib import Path

import numpy as np
import pytest

ROOT = Path("experiments/runs")


def test_one_step_audit():
    def results(run):
        return json.loads((ROOT / run / "result.json").read_bytes())["cases"]

    cases = results("r31a_replay")
    assert cases == results("r31a_slack")
    assert len(cases) == 5
    assert [r["violations"] for r in cases] == [0, 4, 3, 5, 4]
    assert all(r["min_clearance"] < 0 for r in cases)
    assert all(r["contacts"] == 30 for r in cases)
    assert not any(r["area_pass_steps"] for r in cases[1:])
    assert len(cases[0]["area_pass_steps"]) == 15
    assert all(r >= cases[0]["radius"] for _, _, r in cases[0]["area_pass_steps"])


def test_budget_units(monkeypatch):
    for d in (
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
        "r31",
    ):
        monkeypatch.syspath_prepend("experiments/" + d)
    monkeypatch.syspath_prepend(".cache/r14-geometry")
    pytest.importorskip("flint")
    from pricing import CAP, OVERLAP_TOL, PAIRS, constraints, price

    safe, _ = price(3101)
    full, estimate = price(3102)
    _, scale = constraints(full.model, np.zeros(45))
    assert np.array_equal(safe.b[30:], full.b[30:])
    assert np.allclose((full.b[:30] - safe.b[:30]) * scale * 1e-6, OVERLAP_TOL - CAP, atol=1e-19)
    assert 2.87e-10 < estimate < 2.89e-10
    weighted, _ = price(3103)
    assert np.array_equal(full.b, weighted.b)
    assert np.isclose(np.prod(weighted.w[PAIRS] / full.w[PAIRS]), 1)
