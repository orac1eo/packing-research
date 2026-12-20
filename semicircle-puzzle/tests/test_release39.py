"""Check the released integer basis and the separation of shell and core."""

import sys

import numpy as np
import pytest


@pytest.fixture
def release_module(monkeypatch):
    for folder in (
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
    ):
        monkeypatch.syspath_prepend("experiments/" + folder)
    monkeypatch.syspath_prepend(".cache/r14-geometry")
    pytest.importorskip("flint")
    # The standalone round 18 and round 36 scripts each import "alternate".
    # Keep this experiment's module cache local to the fixture.
    previous = sys.modules.pop("alternate", None)
    try:
        import release39

        yield release39
    finally:
        sys.modules.pop("alternate", None)
        if previous is not None:
            sys.modules["alternate"] = previous


def test_core_has_nine_independent_directions(release_module):
    m = release_module
    assert m.MOVE.shape == (45, 40)
    assert np.linalg.matrix_rank(m.MOVE) == 40
    np.testing.assert_array_equal(m.MOVE[m.CORE_COLS], np.eye(40)[31:])
    np.testing.assert_array_equal(m.MOVE[3:6], 0)
    for i, j in [(26, 29), (2, 11)]:
        np.testing.assert_array_equal(m.MOVE[i], m.MOVE[j])


def test_joint_tree_matches_small_sphere(release_module):
    from itertools import product

    m = release_module
    r = 10 * np.eye(40)
    active = [0, 31, 32]
    r[active, active] = 1
    hits, n, total, prefix = m.enumerate_tree(
        r,
        np.zeros(40),
        np.zeros((85, 40)),
        np.ones(85),
        np.zeros((41, 2)),
        np.zeros((30, 5)),
        10000,
        1.45,
        900,
    )
    expected = {p for p in product((-1, 0, 1), repeat=3) if sum(t * t for t in p) <= 1.45**2}
    assert n < 10000 and len(hits) == len(expected)
    assert set(map(tuple, hits[:, active])) == expected
    assert total == 9
    assert set(map(tuple, prefix[:, :2])) == {p[1:] for p in expected}


def test_orientation_recovers_incumbent_centers(release_module):
    import json
    from pathlib import Path

    data = json.loads(Path("solutions/round15_official.json").read_bytes())
    xy = np.rint(np.array([[p["x"], p["y"]] for p in data]) * 1e6)
    g = release_module.Released(1, 310, 0.76, 880)
    for _, _, _, _, poses in g.explore(2137960, 2.948526932599013, 0.082, 130000, 2, 1100):
        for pose in poses:
            y = np.rint(pose[:, :2] * 1e6)
            if np.array_equal(y - y[1], xy - xy[1]):
                return
    pytest.fail("The incumbent relative center grid was lost.")
