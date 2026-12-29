"""Geometric checks for support enumeration at a fixed printed core."""

import json
import sys
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def geometry46(monkeypatch):
    folders = (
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
        "r45b",
        "r46b",
    )
    for folder in folders:
        monkeypatch.syspath_prepend("experiments/" + folder)
    monkeypatch.syspath_prepend(".cache/r14-geometry")
    pytest.importorskip("flint")
    previous = sys.modules.pop("alternate", None)
    try:
        import support46

        yield support46
    finally:
        sys.modules.pop("alternate", None)
        if previous is not None:
            sys.modules["alternate"] = previous


def test_endpoint_and_radial_intersection(geometry46):
    # The two circle equations have different radii at an endpoint and a radial wall.
    r = 2.95
    p = np.array([[[r, 0], [0, 1 - r]], [[0, r], [r - 1, 0]]])
    rr = np.array([r, r - 1])
    centers = geometry46.intersections(p, rr)
    distances = np.linalg.norm(centers[:, :, None, :] - p[:, None, :, :], axis=3)
    np.testing.assert_allclose(distances, np.broadcast_to(rr, distances.shape))
    assert np.all(np.min(np.linalg.norm(centers, axis=2), axis=1) < 1e-13)


@pytest.mark.parametrize("branch", [0, 1])
def test_triangle_mass_matches_volume_derivative(geometry46, branch):
    from partition46 import Triangles, slack
    from pilot41 import SUPPORT, input_bank

    g = geometry46.Shell(branch)
    assert geometry46.topology(g)["free_counts"] == [0, 20, 35, 0]
    m = Triangles(g, branch)
    bank = np.load(input_bank(branch), mmap_mode="r")[:64].copy()
    bank[:, 10] = 0
    h, b = slack(g, bank, SUPPORT)
    assert m.check(h, b) < 1e-7


def test_nested_sweep_locates_both_integer_supports(geometry46):
    from double46 import scan

    s = geometry46
    refs = json.loads((s.CONTROL / "result.json").read_text())["cases"]
    ref = next(x for x in refs if x["fixed_count"] == 1)
    g = s.Shell(ref["branch"])
    p, o = s.support_rows(g, np.array([ref["key"]]))
    grid = s.rel(s.pose(Path(ref["path"])))[s.TEMPLATE, :2]
    r = np.array(ref["rows"])
    t = np.r_[r[np.isin(r, s.FIX)], r[np.isin(r, s.FREE)]]
    radius = ref["score"] * s.SCALE
    found = scan(p[0], o[0], t[None], radius + 2e-6, 4e-6, 2e-6, grid)
    assert found[0, 5] == 1
    excluded = scan(p[0], o[0], t[None], radius - 5e-6, 4e-6, 2e-6, grid)
    assert excluded[0, 5] == 0
