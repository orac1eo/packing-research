"""Check two independent supporting triples on the printed incumbent."""

import pytest


def test_fixed_supports(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.syspath_prepend("experiments")
    from r21.support import check, frame, poses

    points = frame(poses())
    incumbent, below, failed = check(points, 0, 0)
    assert not below and not failed
    improved, below, failed = check(points, 1, 0)
    assert below and failed == [0]

    points[5] = points[0]
    bound, below, _ = check(points, 0, 0)
    assert not below and improved < bound < incumbent
    assert abs(bound - 2.948526926810043) < 1e-14
