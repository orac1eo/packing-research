"""Compare repair support branching with brute force on tiny pose sets."""

from itertools import product

import numpy as np


def test_movement_limit(tmp_path, monkeypatch):
    for folder in ("", "r31b", "r29", "r17c", "r25", "r26", "r34a", "r34", "r37c"):
        monkeypatch.syspath_prepend("experiments/" + folder)
    from cardinality import absolute, compile_solver, search

    exe = tmp_path / "solver"
    compile_solver(exe)
    rng = np.random.default_rng(3721)
    caps = np.zeros(45, dtype=int)
    coords = [0, 2, 3, 6, 7, 8]
    caps[coords] = 1
    poses = np.zeros((3 ** len(coords), 45), dtype=int)
    poses[:, coords] = list(product(range(-1, 2), repeat=len(coords)))
    moved = np.any(poses.reshape(-1, 15, 3), axis=2).sum(axis=1)
    relative = poses.copy()
    for axis in (0, 1):
        relative[:, axis::3] -= poses[:, 3 + axis, None]
    for _ in range(12):
        mat = np.zeros((6, 45), dtype=int)
        mat[:, [0, 2, 6, 7, 8]] = rng.choice([-2, -1, 1, 2], size=(6, 5))
        rhs = rng.integers(-3, 4, size=6)
        rows, _, _ = absolute(mat, rhs, caps)
        np.testing.assert_array_equal(poses @ rows.T, relative @ mat.T)
        valid = (poses @ rows.T <= rhs).all(axis=1)
        for k in range(4):
            reply = search(exe, (rows, rhs, caps), k, 5)
            assert reply["status"] != "limited"
            assert (reply["status"] == "admitted") == (valid & (moved <= k)).any()
