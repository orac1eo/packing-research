"""Check the support diagnostic independently of the search for a full packing."""

import json
from decimal import Decimal
from pathlib import Path

import numpy as np
import pytest


def test_radius_and_containment(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.syspath_prepend("experiments")
    from r23.radius import SOURCE, fixed_margin, triangle

    rows = json.loads(SOURCE.read_text())
    points = np.rint(np.array([[p[k] for k in ("x", "y", "theta")] for p in rows]) * 1e6)
    pts = points[[2, 5, 11], :2]
    radius, center = triangle(pts)
    assert Decimal("2.94852693159913") < radius < Decimal("2.94852693159914")
    assert 0.097 < fixed_margin(points, center, float(radius)) < 0.098
    shift = np.array([132, -327])
    other, moved = triangle(pts[::-1] + shift)
    assert radius == other
    np.testing.assert_allclose(center + shift, moved)
    with pytest.raises(ValueError, match="acute"):
        triangle(np.array([[0, 0], [4, 0], [2, 1]]))


def test_sweep_in_both_directions(monkeypatch: pytest.MonkeyPatch, tmp_path: Path) -> None:
    monkeypatch.syspath_prepend("experiments")
    from r23.radius import CONTROL, SOURCE, kernel

    rows = json.loads(SOURCE.read_text())
    xy = np.rint(np.array([[rows[i]["x"], rows[i]["y"]] for i in (2, 5, 11)]) * 1e6)
    xy[1] -= [20, 1]
    sweep = kernel(str(tmp_path))
    data = np.stack([xy, xy[:, ::-1]])
    hits = np.empty((10, 3), dtype=np.int32)
    assert sweep(data, 2, float(CONTROL), 19, hits, len(hits)) == 0
    n = sweep(data, 2, float(CONTROL), 20, hits, len(hits))
    np.testing.assert_array_equal(hits[:n], [[0, 20, 1], [1, 1, 20]])
