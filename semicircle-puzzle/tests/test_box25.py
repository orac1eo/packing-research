"""Regression checks on the charged domains and exact row arithmetic."""

import json
from hashlib import sha256

import pytest


@pytest.fixture
def box(monkeypatch):
    monkeypatch.syspath_prepend("experiments")
    monkeypatch.syspath_prepend("experiments/r17c")
    from r25 import box

    return box


def test_box_inputs_and_rows(box):
    records = json.loads((box.OUT / "result.json").read_bytes())["runs"]
    assert [row["frame"] for row in records] == [*box.FRAMES, "control"]
    for row in records:
        frame = row["frame"]
        control = frame == "control"
        if control:
            grid = box.poses(box.FILE)
        else:
            grid, spread = box.family(frame)
            assert spread == 1
        assert row["width"] == 3 and row["witness"] == control
        proof = json.loads((box.OUT / f"proof_{frame}_3.json").read_bytes())
        data = box.checked(grid, proof, box.CONTROL if control else box.LEADER, 3, False)
        assert sha256(data.encode()).hexdigest() == row["rows_sha256"]


def test_discarded_angle_and_overflow(box):
    head = "".join(f"3 3 {0 if i == 8 else 3}\n" for i in range(15))
    assert box.audit_rows(head + "1 25 8 1 1 0\n", 3) == [25]
    with pytest.raises(ValueError, match="Projected angle"):
        box.audit_rows(head + "1 25 8 1 1 1\n", 3)
    with pytest.raises(ValueError, match="Unsafe integer"):
        box.audit_rows(head + f"1 {2**63} 8 1 1 0\n", 3)


def test_reject_changed_certificate(box):
    proof = json.loads((box.OUT / "proof_172_3.json").read_bytes())
    grid, _ = box.family(172)
    proof["contacts"][0][-1] += 1
    with pytest.raises(ValueError, match="certificate changed"):
        box.checked(grid, proof, box.LEADER, 3, True)
    proof["normals"][0][1] += 0.5
    with pytest.raises(ValueError, match="Nonintegral normal"):
        box.checked(grid, proof, box.LEADER, 3, False)
