"""Check the discrete exclusion including a positive control and corrupt wall data."""

import json
from fractions import Fraction

import pytest


def test_local_box(monkeypatch, tmp_path):
    monkeypatch.syspath_prepend("experiments")
    from r16_verify import OUT, solve, verify

    assert verify()["witness"] is None
    proof = json.loads((OUT / "proof.json").read_text())
    result = solve(proof["tables"], proof["normals"], proof["lower"], Fraction("2.948526931600"))
    assert result["witness"] is not None
    proof["lower"][2][13] += 1
    (tmp_path / "proof.json").write_text(json.dumps(proof))
    with pytest.raises(ValueError, match="wall inequalities"):
        verify(tmp_path)
