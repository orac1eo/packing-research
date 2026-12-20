"""Check core transfer even when the two reference grids round differently."""

import sys

import numpy as np
import pytest


@pytest.fixture
def paired_module(monkeypatch):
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
    ):
        monkeypatch.syspath_prepend("experiments/" + folder)
    monkeypatch.syspath_prepend(".cache/r14-geometry")
    pytest.importorskip("flint")
    # The standalone round 18 and round 36 scripts each import "alternate".
    # Keep this experiment's module cache local to the fixture.
    previous = sys.modules.pop("alternate", None)
    try:
        import paired

        yield paired
    finally:
        sys.modules.pop("alternate", None)
        if previous is not None:
            sys.modules["alternate"] = previous


def test_transfer_preserves_grid(paired_module):
    mod = paired_module
    g0, g1 = mod.Paired(0), mod.Paired(1)
    cores = np.load(mod.SOURCE, mmap_mode="r")
    for anchor in cores[[0, 2044, 10778, 41233, 85000]]:
        for g in [g0, g1]:
            pose, x, _ = g.fixed(anchor)
            xy = pose[mod.CORE, :2] - pose[1, :2]
            np.testing.assert_array_equal(xy.ravel(), anchor[1:9])
            np.testing.assert_array_equal(pose[[1, 9], 2], anchor[[0, 9]])
            restored = (xy @ mod.rotations(anchor[0])[0].T - x.reshape(15, 3)[mod.CORE, :2]) * 1e-6
            np.testing.assert_allclose(
                restored, g.original[mod.CORE, :2] - g.original[1, :2], atol=2e-15, rtol=0
            )


def test_offsets_must_be_decoded_first(paired_module):
    mod = paired_module
    p = mod.canonical(mod.read_state(mod.A), True).placements
    different = p.copy()
    different[2, 0] += 1e-6
    bank = np.array([[0, 0, 12, 12, 12, 12, 0]])
    grid = mod.printed(p, bank)
    moved = mod.printed(different, bank)
    assert moved[0, 1] - grid[0, 1] == 1
    bank[0, 2] = 7
    np.testing.assert_array_equal(mod.printed(different, bank), grid)


def test_curved_search_matches_brute_force(paired_module, monkeypatch):
    from itertools import product

    monkeypatch.syspath_prepend("experiments/r38")
    from curved import SCALE, N, solve

    rng = np.random.default_rng(3801)
    grid = np.zeros((125, N))
    grid[:, :3] = list(product(range(-2, 3), repeat=3))
    found = 0
    for _ in range(30):
        r = 10 * np.eye(N)
        r[:3, :3] = np.eye(3) + np.triu(rng.uniform(-0.15, 0.15, (3, 3)), 1)
        z = np.zeros(N)
        z[:3] = rng.uniform(-0.4, 0.4, 3)
        motion = rng.normal(0, 0.35, (N + 1, 2))
        g = np.zeros((85, N))
        g[:4, :3] = rng.normal(0, 0.18, (4, 3))
        room = np.ones(85)
        room[:4] = rng.uniform(0.05, 0.35, 4)
        quad = np.zeros((30, 5))
        quad[:4, :3] = rng.normal(0, 0.3, (4, 3))
        a, b, c = quad[:, :3].T
        quad[:, 3] = np.maximum(0, (np.hypot(a - c, 2 * b) - a - c) / 2)
        quad[:, 4] = quad[:, 3] * 1.2**2
        residual = grid @ r.T - z
        t = residual @ motion[:-1] + motion[-1]
        x, y = t.T
        slack = room - residual @ g.T
        slack[:, :30] -= np.column_stack([x * x, 2 * x * y, y * y]) @ quad[:, :3].T
        valid = (
            (np.linalg.norm(residual, axis=1) < 1.65)
            & (np.linalg.norm(t, axis=1) < 1.2)
            & (slack.min(axis=1) >= 0)
        )
        hits, n = solve(r, z, g, room, motion, quad, 10000, 1.65, 1.2 * SCALE)
        assert n < 10000
        assert set(map(tuple, hits)) == set(map(tuple, grid[valid]))
        found += len(hits)
    assert found > 10
