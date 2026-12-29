"""Guard the narrow radial intersection and signed angle branch of body 8."""

import sys

import numpy as np
import pytest


@pytest.fixture
def sweep47_model(monkeypatch):
    folders = (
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
        "r38",
        "r39",
        "r40",
        "r41",
        "r45b",
        "r47b",
    )
    for folder in folders:
        monkeypatch.syspath_prepend("experiments/" + folder)
    monkeypatch.syspath_prepend(".cache/r14-geometry")
    pytest.importorskip("flint")
    previous = sys.modules.pop("alternate", None)
    try:
        import sweep47
        from angle47 import true_areas
        from check47 import OUT, offsets

        yield sweep47, true_areas, offsets, np.load(OUT / "rescued.npy")
    finally:
        sys.modules.pop("alternate", None)
        if previous is not None:
            sys.modules["alternate"] = previous


@pytest.mark.parametrize(("key_index", "first"), [(0, 15), (1, 10)])
def test_long_shift_rescues_both_actual_contacts(sweep47_model, key_index, first):
    sweep, areas, offsets, keys = sweep47_model
    g = sweep.Shell(key_index)
    key = keys[key_index]
    x = sweep.model(g, key[None])
    p = sweep.physical(g, key)
    result = sweep.scan(x)[0]
    assert result[6] == 999 and result[5] == first
    assert first in offsets(x[0])
    steps = np.r_[np.arange(-3, 4), first - 1, first, int(key[-1])]
    actual = areas(p, steps)
    assert (actual[:-2, 0] > 1).all()
    assert (actual[-2:] < 1).all()
    assert abs(actual[3, 0] - result[0]) < 1e-9
    assert 0 <= result[1] - actual[3, 1] < 1e-6


def test_disjoint_rectangle_excludes_every_shift(sweep47_model):
    sweep, _, offsets, keys = sweep47_model
    g = sweep.Shell(0)
    x = sweep.model(g, keys[:1])
    # Increase the signed penetration above the continuous optimum.
    x[0, 3] = 3.41
    assert not len(offsets(x[0]))
    assert sweep.scan(x)[0, 5] == 999
