"""Check ordered core alternatives, disjoint banks and direct polygon decisions."""

import json

import numpy as np
import pytest


@pytest.fixture
def research(monkeypatch):
    for directory in (
        "experiments",
        "experiments/r14b",
        "experiments/r15",
        "experiments/r17b",
        "experiments/r19",
        "experiments/r21",
        "experiments/r23",
        "experiments/r24",
        ".cache/r14-geometry",
    ):
        monkeypatch.syspath_prepend(directory)
    pytest.importorskip("flint")


def test_bank_is_disjoint(research):
    from rescan import PRIOR, keys
    from run_slices import ROOT

    new = np.load(ROOT / "r24a_bank/pool.npy")
    ids = keys(new)
    assert len(np.unique(ids)) == len(ids)
    assert not np.isin(ids, keys(np.load(PRIOR))).any()


def test_four_agrees_with_previous_minimum(research, tmp_path):
    from bank import RADIUS, dual_coefficients, make_model, priorities
    from projection import POOL
    from rescan import compile_kernel

    m = make_model()
    rows = priorities(m, RADIUS)
    scan = compile_kernel(tmp_path)
    for anchor in np.load(POOL)[[17, 37611, 81500, 189001]]:
        out = np.zeros((4, 6))
        scan(
            int(anchor[0]),
            1,
            np.ascontiguousarray(m.state.placements),
            rows,
            dual_coefficients(rows),
            out,
        )
        assert abs(out[0, 0] - anchor[1]) < 1e-8
        np.testing.assert_array_equal(out[0, 1:], anchor[2:])
        assert np.all(np.diff(out[:, 0]) >= 0)


def test_area_recheck_accepts_control_rejects_collision(research):
    from geometric import Geometric, check_angles
    from projection import BASE

    pairs = Geometric(455, 0.0072, 880, 0, 0).model.pairs
    grid = np.array([[p[k] for k in ("x", "y", "theta")] for p in json.loads(BASE.read_bytes())])
    passed, areas, turn = check_angles(grid, pairs)
    assert passed is grid and turn == 0 and areas.max() <= 1e-6
    grid[3] = grid[0]
    assert check_angles(grid, pairs)[0] is None


def test_pair_masks_match_rejected_and_accepted_files(research):
    from geometric import Geometric
    from projection import BASE
    from repair import masks
    from run_slices import ROOT

    pairs = Geometric(455, 0.0072, 880, 0, 0).model.pairs
    cases = [
        (BASE, set()),
        (ROOT / "r24d_rejections/rejected_172_0_0.json", {(0, 7), (7, 12), (12, 13), (13, 14)}),
    ]
    for file, expected in cases:
        p = np.array([[r[k] for k in ("x", "y", "theta")] for r in json.loads(file.read_bytes())])
        failed = {(i, j) for i, j, rows in masks(p, pairs) if not rows[13] & (1 << 13)}
        assert failed == expected
