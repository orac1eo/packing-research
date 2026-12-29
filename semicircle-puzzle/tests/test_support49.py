"""Regression for selecting four integer columns at a conditioned wall."""

import json
import sys

import numpy as np
import pytest


@pytest.fixture
def control49_module(monkeypatch):
    for name in (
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
        "r46b",
        "r48b",
        "r49c",
    ):
        monkeypatch.syspath_prepend("experiments/" + name)
    monkeypatch.syspath_prepend(".cache/r14-geometry")
    pytest.importorskip("flint")
    previous = sys.modules.pop("alternate", None)
    try:
        import control49

        yield control49
    finally:
        sys.modules.pop("alternate", None)
        if previous is not None:
            sys.modules["alternate"] = previous


def test_double_lift_locks_precisely_two_centers(control49_module):
    from itertools import combinations

    from section49 import FREE, TEMPLATE, embed

    for i, j in combinations(FREE, 2):
        _, lift = embed(int(i), int(j))
        assert np.linalg.matrix_rank(lift) == 27
        for w in FREE:
            body = TEMPLATE[w]
            assert lift[body * 3 : body * 3 + 2].any() == (w not in (i, j))
    with pytest.raises(ValueError):
        embed(5, 5)


def test_recovered_circle_and_shell(control49_module):
    c = control49_module
    from section49 import prepare
    from support46 import row_radii, support_rows

    ref = json.loads(c.SOURCE.read_bytes())[0]
    row, _grid, task = c.fixture(ref)
    g = c.model(ref["reference"]["branch"])
    points, _ = support_rows(g, task)
    tri = row[0, 2:5].astype(int)
    points[0, tri[1:]] = row[0, 5:9].reshape(2, 2)
    radius = np.linalg.norm(points[0, tri] - row[0, 10:12], axis=1) + row_radii()[tri]
    np.testing.assert_allclose(radius, row[0, 9], rtol=0, atol=3e-7)
    assert abs(row[0, 9] / 1e6 - ref["reference"]["score"]) < 2e-12
    q = c.trial(g, ref, 0.085)
    assert q["new_recovery"]
    wrong = np.repeat(row, 2, axis=0)
    wrong[1, 3:5] = wrong[0, 4:2:-1]
    with pytest.raises(AssertionError):
        prepare(g, np.repeat(task, 2, axis=0), wrong)


def test_pair_batches_are_a_permutation(control49_module):
    from pilot49 import batches

    controls = json.loads(control49_module.SOURCE.read_bytes())
    rows = np.array([r["row"] for r in controls])
    rows[:, 0] = np.arange(len(rows))
    bank = np.array([r["reference"]["key"] for r in controls])
    order = []
    for chunk in batches(rows, bank, 0):
        assert (np.diff(bank[chunk, 0]) >= 0).all()
        assert len(np.unique(rows[chunk, 3:5], axis=0)) == 1
        order.extend(chunk)
    assert sorted(order) == list(range(len(rows)))


def test_independent_wall_verifier_detects_a_one_step_error(control49_module):
    from verify49 import geometry

    controls = json.loads(control49_module.SOURCE.read_bytes())
    bank = np.array([r["reference"]["key"] for r in controls])
    rows = np.array([r["row"] for r in controls])
    rows[:, 0] = np.arange(len(rows))
    assert geometry(rows, bank) < 2e-7
    rows[0, 5] += 1
    with pytest.raises(AssertionError):
        geometry(rows, bank)
