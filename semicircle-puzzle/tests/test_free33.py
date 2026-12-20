"""Check an orientation search that ignores the archived center assignments."""

import numpy as np
import pytest


def test_relative_recovery(monkeypatch):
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
        "r33",
    ):
        monkeypatch.syspath_prepend("experiments/" + sub)
    monkeypatch.syspath_prepend(".cache/r14-geometry")
    pytest.importorskip("flint")
    from free import BASE, BEST, CONFIG, Free, read

    p = read(BASE)
    p[:, :2] -= p[1, :2].copy()
    shift, reg, radius = CONFIG[3301]
    model = Free(shift, reg)
    trials, n = model.extend(round(p[1, 2] * 1e6), 0, BEST + 1e-9, radius)
    assert n > 0
    assert any(np.max(abs(q - p)) < 1e-10 for q in trials)
    assert model.rotation(3141592) is None
