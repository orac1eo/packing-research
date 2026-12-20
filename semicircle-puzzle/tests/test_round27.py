"""Check the 85-row search against direct integer enumeration."""

import itertools

import numpy as np
import pytest


@pytest.fixture
def model(monkeypatch):
    for path in ("", "r14b", "r15", "r17b", "r19", "r21", "r23", "r24", "r25", "r26", "r27"):
        monkeypatch.syspath_prepend("experiments/" + path)
    monkeypatch.syspath_prepend(".cache/r14-geometry")
    pytest.importorskip("flint")
    import angles

    return angles


def test_last_wall_prunes_all(model):
    G = np.zeros((85, 40))
    room = np.ones(85)
    room[-1] = -0.001
    for kernel in (model.CPP, model.PACKED):
        hits, n = model.separated(np.eye(40), np.zeros(40), G, room, 0.1, 100, kernel)
        assert not len(hits)
        assert n <= 4


def test_integer_ball_agreement(model):
    rng = np.random.default_rng(15127)
    for _ in range(8):
        tri = np.eye(40) * 4
        tri[:3, :3] = np.triu(rng.normal(0, 0.13, (3, 3))) + np.eye(3)
        z = np.zeros(40)
        z[:3] = rng.uniform(-0.5, 0.5, 3)
        G = np.zeros((85, 40))
        G[:, :3] = rng.normal(size=(85, 3))
        room = rng.uniform(1.4, 4.8, 85)
        expected = set()
        for xyz in itertools.product(range(-5, 6), repeat=3):
            residual = tri[:3, :3] @ xyz - z[:3]
            if np.linalg.norm(residual) <= 1.8 and np.all(G[:, :3] @ residual <= room):
                expected.add(xyz)
        for kernel in (model.CPP, model.PACKED):
            hits, n = model.separated(tri, z, G, room, 1.8, 5000, kernel)
            assert n < 5000
            assert {tuple(row[:3]) for row in hits} == expected


def test_signed_rotation_cache_and_control(model):
    from conflicts import BASE, BEST, read

    p = read(BASE)
    solver = model.Window(p, 0.00014, "packed")
    for angle in (301, -300, 350, -350):
        solver.rotation(angle)
    assert solver.reductions == 2
    q, n, _ = solver.search(0, 0, BEST + 1e-10, 0.092, 180000, 0.01)
    assert n < 180000
    assert any(np.array_equal(trial, p) for trial in q)
