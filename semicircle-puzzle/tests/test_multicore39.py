"""A changed angle alone cannot serve as a released-center control."""

import json
from pathlib import Path

import numpy as np

RUNS = Path("experiments/runs")
BANK = RUNS / "r39c_multi"


def test_alternates_move_relative_centers_at_fixed_orientation():
    anchors = np.load(BANK / "primary.npy")
    cores = np.load(BANK / "second.npy")
    prices = np.load(BANK / "prices.npy")
    report = json.loads((BANK / "result.json").read_text())
    assert cores.shape == anchors.shape == (report["fresh"], 10)
    np.testing.assert_array_equal(anchors[:, 0], cores[:, 0])
    moved = (anchors[:, 1:9] != cores[:, 1:9]).reshape(-1, 4, 2).any(axis=2)
    assert moved.any(axis=1).all()
    np.testing.assert_array_equal(moved.sum(axis=0), report["moved_relative_centers"])
    assert np.all(np.diff(prices.min(axis=1)) >= 0)
    assert np.unique(cores, axis=0).shape == cores.shape
    archived = np.load(RUNS / "r37a_pair" / "cores.npy")
    assert set(cores[:, 0]) <= set(archived[:, 0])
    keys = {row.tobytes() for row in archived}
    assert archived.dtype == cores.dtype
    assert all(row.tobytes() not in keys for row in cores)


def test_positive_control_keeps_selected_grid():
    run = RUNS / "r39c_complete"
    records = (run / "trials.jsonl").read_text().splitlines()
    arms = set()
    for line in records:
        event = json.loads(line)
        arms.add(event["arm"])
        name = "primary" if event["arm"] == "primary" else "second"
        anchor = np.load(BANK / f"{name}.npy", mmap_mode="r")[event["index"]]
        rows = json.loads((run / event["file"]).read_text())
        grid = np.rint([[d[k] * 1e6 for k in ("x", "y", "theta")] for d in rows])
        relative = grid[[2, 8, 11, 9], :2] - grid[1, :2]
        np.testing.assert_array_equal(relative.ravel(), anchor[1:9])
        np.testing.assert_array_equal(grid[[1, 9], 2], anchor[[0, 9]])
    assert {"relaxed", "primary"} <= arms
