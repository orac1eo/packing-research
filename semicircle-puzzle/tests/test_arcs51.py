"""Interval joins on a known signed wall chart."""

import sys
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def modules(monkeypatch):
    for p in (
        "",
        "r14b",
        "r15",
        "r17b",
        "r19",
        "r21",
        *[f"r{i}" for i in range(23, 31)],
        *[f"r{i}" for i in range(35, 50)],
        "r45b",
        "r46b",
        "r48b",
        "r49c",
        "r50",
        "r51",
    ):
        monkeypatch.syspath_prepend(str(Path("experiments") / p))
    monkeypatch.syspath_prepend(".cache/r14-geometry")
    pytest.importorskip("flint")
    previous = sys.modules.pop("alternate", None)
    try:
        import arcs51
        import complete51
        import scan51

        yield arcs51, complete51, scan51
    finally:
        sys.modules.pop("alternate", None)
        if previous is not None:
            sys.modules["alternate"] = previous


def test_join_matches_nested_at_two_widths(modules):
    arcs, _, _ = modules
    m = arcs.Triangles(arcs.Shell(0), 0)
    rows = np.ascontiguousarray(arcs.other(m), np.int32)
    bank = np.load(arcs.input_bank(0))
    p, o = arcs.support_rows(m.g, bank[:1])
    for width in (arcs.W, 0.00035):
        fast = arcs.join(p[0], o[0], rows, arcs.H, width)
        slow = arcs.capture(m, bank[0], arcs.H, width)[2]
        assert len(fast) > 0
        np.testing.assert_array_equal(arcs.sorted_rows(fast)[:, :7], arcs.sorted_rows(slow)[:, :7])
        np.testing.assert_allclose(
            arcs.sorted_rows(fast)[:, 7:], arcs.sorted_rows(slow)[:, 7:], rtol=0, atol=2e-7
        )


def test_join_refuses_malformed_shapes(modules):
    arcs, _, _ = modules
    with pytest.raises(ValueError):
        arcs.join(np.zeros((9, 2)), np.zeros(2), np.zeros((35, 3), dtype=np.int32))
    with pytest.raises(ValueError):
        arcs.join(np.zeros((11, 2)), np.zeros(2), np.zeros((35, 3), dtype=np.int32), width=-1)


def test_arc_selection_and_parity(modules):
    _, complete, scan = modules
    rows = np.zeros((6, 15))
    rows[:, 0] = np.arange(0, 12, 2)
    rows[:, 4] = 7
    rows[:, 12] = [1, 3, 2, 4, 4, 1]
    keep = scan.retain(rows, 3)
    assert keep[:, 0].tolist() == [6, 8, 2]
    complete.validate_rows(keep, 0)
    with pytest.raises(ValueError):
        complete.validate_rows(keep, 1)
    keep[0, 5] = 0.5
    with pytest.raises(ValueError):
        complete.validate_rows(keep, 0)
