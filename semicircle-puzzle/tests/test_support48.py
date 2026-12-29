"""Regression for selecting two integer columns at a conditioned wall."""

import json
import sys

import numpy as np
import pytest


@pytest.fixture
def control48_module(monkeypatch):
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
    ):
        monkeypatch.syspath_prepend("experiments/" + name)
    monkeypatch.syspath_prepend(".cache/r14-geometry")
    pytest.importorskip("flint")
    previous = sys.modules.pop("alternate", None)
    try:
        import control48

        yield control48
    finally:
        sys.modules.pop("alternate", None)
        if previous is not None:
            sys.modules["alternate"] = previous


def test_conditioned_lift_removes_only_the_locked_center(control48_module):
    from section48 import TEMPLATE, embed

    for j in [2, 5, 7, 10]:
        _, lift = embed(j)
        assert np.linalg.matrix_rank(lift) == 29
        body = TEMPLATE[j]
        assert not lift[body * 3 : body * 3 + 2].any()
        assert lift[body * 3 + 2].any()


def test_conditional_support_recovers_control(control48_module):
    c = control48_module
    row = next(
        r
        for r in json.loads(c.SOURCE.read_bytes())
        if r["reference"]["path"] == "solutions/round40_official.json"
    )
    result = c.trial(c.model(1), row, 0.071)
    assert result["new_recovery"] and result["new_norm"] < 0.041
