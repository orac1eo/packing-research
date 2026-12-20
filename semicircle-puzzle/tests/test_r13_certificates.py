"""Independent checks for the radial proof, its obstruction, and the local gauge."""

import subprocess
from fractions import Fraction as Q
from pathlib import Path

import numpy as np


def test_angle_constants_and_polygon_transfer():
    # Alternating series for Machin's formula for pi.
    def atan(n):
        return sum(Q((-1) ** k, (2 * k + 1) * n ** (2 * k + 1)) for k in range(14))

    pi_lo = 16 * atan(5) - 4 * (atan(239) + Q(1, 29 * 239**29))
    pi_hi = 16 * (atan(5) + Q(1, 29 * 5**29)) - 4 * atan(239)
    x, y = pi_lo / 10**6, pi_hi / 10**6
    scale = 10**15
    assert 3141592653 < scale * (x - y**3 / 6) < scale * y < 3141592654
    assert (
        999999999995065
        < scale * (1 - y * y / 2)
        < scale * (1 - x * x / 2 + y**4 / 24)
        < 999999999995066
    )
    inner = Q("0.9999999")
    loss = Q(".00113")
    assert 1 - (pi_hi / 8190) ** 2 / 2 > inner
    assert pi_lo * (inner * loss / 2) ** 2 > Q("1e-6")
    assert Q("2.833") * inner * (1 - loss) - Q("1e-9") > Q("2.829798")


def test_cover_proof_and_rejection_of_an_insufficient_measure(tmp_path):
    checker = tmp_path / "proof"
    subprocess.run(
        ["c++", "-std=c++17", "-O3", "experiments/r13a/check.cpp", "-o", checker], check=True
    )
    witness = Path("experiments/runs/r13a_radial/tangent_2833000_160.txt")
    result = subprocess.run([checker, witness], text=True, capture_output=True, check=True)
    assert "2833000 rings 126" in result.stdout
    bad = tmp_path / "one.txt"
    bad.write_text("2833000\n2500000 1\n")
    assert subprocess.run([checker, bad], check=False, capture_output=True).returncode == 1


def test_obstructions():
    result = subprocess.run(
        ["python3", "-I", "experiments/r13b/verify.py"], capture_output=True, text=True, check=True
    )
    assert "Pair cut 632451" in result.stdout


def test_tangent_gauge(monkeypatch):
    monkeypatch.syspath_prepend("experiments")
    from r13d import make_model, tangent

    model = make_model()
    basis = tangent(model)
    assert basis.shape == (46, 3)
    v = basis[:-1].reshape(15, 3, 3)
    left = np.einsum("ij,ijk->ik", model.left, v[model.edges[:, 0]])
    right = np.einsum("ij,ijk->ik", model.right, v[model.edges[:, 1]])
    wall = np.einsum("ij,ijk->ik", model.wall_grad, v[model.wall_ids])
    assert np.max(abs(left + right)) < 1e-10
    assert np.max(abs(wall - basis[-1])) < 1e-10
    assert np.max(abs(v[0, 2] - v[3, 2])) < 1e-10
    assert np.max(abs(v[1, 2])) < 1e-10
