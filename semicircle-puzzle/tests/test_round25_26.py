"""Check angle costs, conditional supports and exact translation bookkeeping."""

import numpy as np
import pytest


@pytest.fixture
def research(monkeypatch):
    for path in ("", "r14b", "r15", "r17b", "r19", "r21", "r23", "r24", "r17c", "r25", "r26"):
        monkeypatch.syspath_prepend(f"experiments/{path}")
    monkeypatch.syspath_prepend(".cache/r14-geometry")


def test_wall_and_flat_costs(research):
    pytest.importorskip("flint")
    from tilts import FRAMES, chords, contact_system, indices, read, source, supports, wedge

    for frame, third in zip(FRAMES, (0, 11, 6), strict=True):
        p = read(source(frame))
        g = contact_system(p)
        assert set(supports(g)) == {1, 5, third}
        assert not {3, 4, 5, 15, 16, 3 * third, 3 * third + 1}.intersection(indices(g, "active"))
        for i, j in ((0, 3), (8, 9)):
            A, b = chords(p, i, j)
            n = np.array([np.cos(p[i, 2]), np.sin(p[i, 2])])
            delta = p[j, :2] - p[i, :2]
            v = delta @ [-n[1], n[0]]
            phi = ((p[j, 2] - p[i, 2]) % (2 * np.pi) - np.pi) * 1e6
            for h in range(-10, 11):
                predicted = min(b - h * A[:, 3 * j + 2]) + 1e6 * delta @ n
                assert predicted == pytest.approx(wedge(phi + h, v), abs=1e-8)


def test_translation_and_dual_control(research):
    from bounds26 import dual_rows, system
    from box import CONTROL
    from close import absolute

    a, b, k = system(0, CONTROL)
    augmented, caps = dual_rows(a, b, k)
    assert min(caps) >= 0 and len(augmented) > len(a)
    rows, _, _ = absolute(augmented, caps, k, 4)
    x = np.arange(45) % 9 - 4
    y = x.reshape(15, 3).copy()
    y[:, :2] -= y[1, :2].copy()
    assert np.array_equal(rows @ x, augmented @ y.ravel())


def test_full_lattice_and_high_mask(research):
    pytest.importorskip("flint")
    from free26 import LIFT, D, enumerate_ball

    assert LIFT.shape == (45, 40)
    assert np.array_equal(LIFT[11], LIFT[2]) and np.array_equal(LIFT[26], LIFT[29])
    assert not LIFT[3:6].any()
    room = np.ones(D)
    T = np.eye(D)
    z = np.zeros(D)
    hits, _ = enumerate_ball(T, z, T, room, 0.1, 100)
    assert len(hits) == 1
    room[39] = -0.01
    hits, _ = enumerate_ball(T, z, T, room, 0.1, 100)
    assert not len(hits)
