"""Multi-step support cuts and independent finite-domain checker."""

import json
import subprocess

import pytest


def test_overlap_certificate(monkeypatch):
    monkeypatch.syspath_prepend("experiments")
    monkeypatch.syspath_prepend("experiments/r17c")
    from geometry import area, check_pair
    from proof import OUT, F, source

    square = [(0, 0), (5, 0), (5, 5), (0, 5)]
    assert area(square, [(1, 1), (8, 1), (8, 8), (1, 8)]) == 32
    assert area(square, [(5, 1), (7, 1), (7, 3), (5, 3)]) == 0
    with pytest.raises(ValueError, match="Incomplete polygon"):
        area(square, square[:2])
    poses = source()
    proof = json.loads((OUT / "main" / "proof.json").read_bytes())
    i, j, g, rhs, marks, least = proof["contacts"][0]
    assert check_pair(poses[i], poses[j], 3, g, rhs, marks, F) == least
    with pytest.raises(ValueError, match="Failed corner"):
        check_pair(poses[i], poses[j], 3, g, rhs - F, marks, F)


def test_two_step_controls(monkeypatch, tmp_path):
    monkeypatch.syspath_prepend("experiments")
    monkeypatch.syspath_prepend("experiments/r17c")
    from proof import BOUND, OUT, ROOT, Q, instance, solve, source

    poses = source()
    proof = json.loads((OUT / "main" / "proof.json").read_bytes())
    # The verified width-three cuts remain necessary in every smaller box.
    proof["width"] = 2
    exe = tmp_path / "check"
    subprocess.run(["c++", "-O3", "-std=c++17", ROOT / "recheck.cpp", "-o", exe], check=True)
    for bound, expected in ((BOUND, False), (Q("2.948526931600"), True)):
        data = instance(poses, proof, bound)
        result = solve(data)
        assert (result["witness"] is not None) == expected
        standalone = subprocess.check_output([exe], input=data, text=True)
        nodes, witness = map(int, standalone.split())
        assert bool(witness) == expected
        if not expected:
            assert nodes == result["nodes"]
