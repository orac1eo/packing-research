"""Regression tests for omitted wall conflicts."""

import json
from pathlib import Path

import pytest


def test_cover_includes_all_conflicts(monkeypatch):
    for path in ("", "r14b", "r15", "r17b", "r19", "r21", "r23", "r24", "r25", "r26", "r27"):
        monkeypatch.syspath_prepend(f"experiments/{path}")
    monkeypatch.syspath_prepend(".cache/r14-geometry")
    pytest.importorskip("flint")
    from walls27 import minimum_cover

    # The most common row 0 costs three choices, whereas 1 and 2 suffice.
    edges = [(0, 1), (0, 1, 3), (0, 2), (0, 2, 4), (1, 5), (2, 6)]
    assert set(minimum_cover(edges)) == {1, 2}
    assert minimum_cover([]) == ()
    assert minimum_cover([(2,), ()]) is None


def test_empirical_cover_rejects_only_omitted_rows():
    folder = Path("experiments/runs/r27b_walls")
    report = json.loads((folder / "result.json").read_bytes())
    covered = 0
    for file in folder.glob("frame_*.json"):
        frame = json.loads(file.read_bytes())
        selected = {frame["triples"].index(label) for label in report["passing"]["cover"]}
        for row in frame["cases"]:
            assert set(row["selected"]).isdisjoint(row["violated"])
            if row["area"] <= 1e-6:
                assert selected.intersection(row["violated"])
                covered += 1
    assert covered == report["passing"]["count"] > 0
