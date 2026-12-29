"""Normal-distance checks against the full polygons at the area limit."""

import sys
from pathlib import Path

import numpy as np
import pytest

from semipack.geometry import PairTable


@pytest.fixture
def calibration(monkeypatch):
    for p in (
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
        "r45",
    ):
        monkeypatch.syspath_prepend(str(Path("experiments") / p))
    monkeypatch.syspath_prepend(".cache/r14-geometry")
    pytest.importorskip("flint")
    old = sys.modules.pop("alternate", None)
    try:
        import calibration45

        yield calibration45
    finally:
        sys.modules.pop("alternate", None)
        if old is not None:
            sys.modules["alternate"] = old


def test_normal_inversion_with_shared_body(calibration):
    from semicircle_packing.geometry import Semicircle, semicircle_polygon

    rows = np.array([[0, 0, 0], [1.99992, 0, np.pi], [1.99991, 0, np.pi]])
    pairs = PairTable(np.array([0, 0]), np.array([1, 2]))
    directions = np.array([[1.0, 0.0], [1.0, 0.0]])
    distances = calibration.measure(rows, pairs, directions)
    assert distances[0] > 0 > distances[1]
    assert abs(distances[0] - distances[1] - 10.0) < 2e-6
    for i, distance in enumerate(distances):
        left = semicircle_polygon(Semicircle(distance / 1e6, 0, 0))
        right = semicircle_polygon(Semicircle(*rows[i + 1]))
        assert abs(left.intersection(right).area - 1e-6) < 2e-14
    assert rows[0, 0] == 0


def test_normal_inversion_detects_unbracketed_clearance(calibration):
    rows = np.array([[0, 0, 0], [2.0001, 0, np.pi]])
    with pytest.raises(ValueError, match="Unbracketed"):
        calibration.measure(rows, PairTable.upper(2), np.array([[1.0, 0.0]]))
