"""Test integer center preservation and the signed-angle chart discontinuity."""

import numpy as np
import pytest


@pytest.fixture
def rotation(monkeypatch):
    for sub in (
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
        "r31",
        "r32",
    ):
        monkeypatch.syspath_prepend("experiments/" + sub)
    import turns

    return turns


def test_square_preserves_centers_but_changes_tilt(rotation):
    p = rotation.read(rotation.BASE)
    for k in range(4):
        q = rotation.turn(p, k)
        assert np.all(abs(q[:, 2]) <= np.pi)
        assert np.allclose(np.rint(q[:, :2] * 1e6), q[:, :2] * 1e6, rtol=0, atol=1e-8)
        assert np.allclose(rotation.turn(q, (-k) % 4), p, rtol=0, atol=1e-14)
        if k:
            residual = q[:, 2] * 1e6 - np.rint(q[:, 2] * 1e6)
            assert np.max(abs(residual)) > 0.1
    assert len(rotation.inputs()) == 10


def test_residual_recovery(rotation, monkeypatch):
    monkeypatch.syspath_prepend(".cache/r14-geometry")
    pytest.importorskip("flint")
    from pilot32 import BEST, Phase

    p = rotation.read(rotation.BASE)
    model = Phase(rotation.turn(p, 0))
    trials, nodes = model.extend(0, 0, BEST + 1e-9, 0.099)
    assert nodes > 0
    assert any(np.array_equal(row, p) for row in trials)
