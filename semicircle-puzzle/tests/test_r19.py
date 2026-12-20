"""Check both canonical branches, the disjoint orientation list and a full recovery."""

import json

import numpy as np
import pytest


def prepare(monkeypatch):
    for directory in (
        "experiments",
        "experiments/r14b",
        "experiments/r15",
        "experiments/r17b",
        "experiments/r19",
        ".cache/r14-geometry",
    ):
        monkeypatch.syspath_prepend(directory)
    pytest.importorskip("flint")


def test_grid_difference(monkeypatch):
    prepare(monkeypatch)
    from slices import LIFT, THREE, ZERO, tilt_changes

    for start, expected in [
        (-3141592, [-3141592, -3141593, -3141591]),
        (3141594, [3141593, 3141594, 3141592]),
    ]:
        base = np.zeros((15, 3))
        base[3, 2] = start
        assert [start + dt for dt, _ in tilt_changes(base, 3)] == expected
    assert np.array_equal(LIFT[ZERO], LIFT[THREE])
    assert np.array_equal(np.delete(LIFT, THREE, axis=0), np.eye(31))


def test_disjoint_angles(monkeypatch):
    prepare(monkeypatch)
    from run_slices import EXTRA, POOL, order, sha256_file

    old = np.load(POOL, mmap_mode="r")
    new = np.load(EXTRA, mmap_mode="r")
    manifest = json.loads((EXTRA.parent / "result.json").read_text())
    assert manifest["pool_sha256"] == sha256_file(EXTRA)
    assert not np.intersect1d(old[:, 0], new[:, 0]).size
    assert len(np.unique(new[:, 0])) == len(new)
    sample = new[:8009]
    assert sorted([*order(sample, 0, 2), *order(sample, 1, 2)]) == list(range(len(sample)))


def test_slice_recovery(monkeypatch):
    prepare(monkeypatch)
    from pilot import BASE, POOL
    from slices import Slices

    model = Slices(455, 0.008, 950)
    target = (2.948526931599013 - model.model.state.radius) * 1e6 + 0.0004
    row = np.load(POOL, mmap_mode="r")[37611]
    p = np.array([[r[k] for k in ("x", "y", "theta")] for r in json.loads(BASE.read_bytes())])
    trials = [y for _, _, _, ys in model.candidates(row, target, 0.0775, 90000, 3) for y in ys]
    assert any(np.array_equal(np.rint(y * 1e6), np.rint(p * 1e6)) for y in trials)
