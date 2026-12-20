"""Check the signs of soft motion and the compiled interval screen."""

import numpy as np
import pytest


@pytest.fixture
def api(monkeypatch):
    for path in (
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
    ):
        monkeypatch.syspath_prepend("experiments/" + path)
    monkeypatch.syspath_prepend(".cache/r14-geometry")
    pytest.importorskip("flint")
    import coupled

    return coupled


def test_interval_enumeration(api):
    rng = np.random.default_rng(2901)
    n = api.N
    T = np.eye(n) * 4
    T[:2, :2] = np.eye(2)
    z = np.zeros((1, n))
    G = np.zeros((api.ROWS, n))
    G[:6, :2] = rng.normal(size=(6, 2))
    G[85:87, :2] = -np.eye(2)
    room = np.ones((1, api.ROWS)) * 2
    room[:, 85:87] = [0.2, -0.31]
    q = np.zeros((30, 6))
    q[:, 0] = 1
    for pair in ((0.9, 0.6), (0.9, -0.6), (-0.3, -0.6)):
        q[0, 2:4] = pair
        hits, _ = next(api.search(T, z, G, room, q, 2.7, 1000))
        expected = set()
        for i in range(-2, 3):
            for j in range(-2, 3):
                point = np.array([i, j])
                if i * i + j * j > 2.7**2 or (G[:6, :2] @ point > 2).any():
                    continue
                if G[0, :2] @ point + np.dot(pair, (point + room[0, 85:87]) ** 2) <= 2:
                    expected.add((i, j))
        assert {tuple(h[:2]) for h in hits} == expected


def test_cancel_and_recover(api):
    from conflicts import BASE, BEST, read
    from extend import BANK, CONTROL

    model = api.Coupled((450, 110), 490, 0.0075, 900)
    w = model.combinations[0]
    assert np.linalg.norm(w @ model.a[:30, 39:42]) < 1e-12
    assert set(np.nonzero(w)[0]) == {11, 20, 28, 29}
    anchor = np.load(BANK, mmap_mode="r")[CONTROL]
    hits = model.candidates(anchor, BEST + 1e-9, 0.083, 180000, 2, 800)
    assert any(np.array_equal(p, read(BASE)) for _, _, _, rows in hits for p in rows)
