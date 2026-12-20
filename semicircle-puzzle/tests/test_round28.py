"""Check sharding and recovery with no free poses supplied to the solver."""

import numpy as np
import pytest


@pytest.fixture
def research(monkeypatch):
    for path in ("", "r14b", "r15", "r17b", "r19", "r21", "r23", "r24", "r25", "r26", "r27", "r28"):
        monkeypatch.syspath_prepend("experiments/" + path)
    monkeypatch.syspath_prepend(".cache/r14-geometry")
    pytest.importorskip("flint")


def test_shards_cover_incomplete_blocks(research):
    from pilot28 import order

    pool = np.random.default_rng(2801).integers(-5, 5, (103, 7))
    indices = [idx for i in range(4) for idx in order(pool, i, 4, 20)]
    assert sorted(indices) == list(range(len(pool)))


def test_control_and_change_of_coordinates(research):
    from calibrate28 import SETTINGS
    from conflicts import BASE, BEST, read
    from extend import BANK, CONTROL, Extension

    g = Extension(*SETTINGS[0])
    anchor = np.load(BANK, mmap_mode="r")[CONTROL]
    _, _, T, _, G, _ = g.setup(anchor, BEST + 1e-9, 3, 750)
    _, _, D = g.fixed(anchor)
    assert np.allclose(
        G[:30, :31] @ T[:31, :31], g.a[:30, :45] @ D @ g.lift @ g.transform, atol=1e-9
    )
    expected = read(BASE)
    trials = list(g.candidates(anchor, BEST + 1e-9, 0.064, 160000, 3, 750))
    assert any(np.array_equal(p, expected) for _, _, _, rows in trials for p in rows)
