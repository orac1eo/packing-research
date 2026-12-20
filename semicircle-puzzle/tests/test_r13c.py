"""Check contact sensitivities, stress and canonical assignment with a free center."""

from pathlib import Path

import numpy as np
import pytest


def test_center_assignment(monkeypatch):
    cpu = Path("/proc/cpuinfo")
    if not cpu.exists() or not {"avx2", "popcnt"}.issubset(cpu.read_text().split()):
        pytest.skip("The C pilot requires AVX2 and POPCNT")
    monkeypatch.syspath_prepend("experiments")
    from r13c import THRESHOLD, dual_bounds, make_model, project, samples, screen

    m = make_model()
    w = dual_bounds(m)
    phases = samples(1301, 0)
    hit, poses, stats = project(m, w, phases, 0.84)
    assert len(hit) > 0 and stats[1] >= len(hit)
    assert np.abs(poses[:, :, 2]).max() < np.pi
    estimates = screen(m, w, phases[hit], poses)
    assert np.max(estimates) < m.state.radius + 1e-6 * THRESHOLD + 1e-10
    assert np.min(estimates) < 2.9485271137


def test_stress_and_local_curvature(monkeypatch):
    monkeypatch.syspath_prepend("experiments")
    from r13c_stress import analytic_response, constraints, flexes, make_model, response, stresses

    model = make_model()
    a, scale = constraints(model, np.zeros(45))
    scale = scale.reshape(-1, 1)
    jac = (a[:30, :45] * scale).reshape(30, 15, 3)
    np.testing.assert_allclose(jac[np.arange(30), model.edges[:, 0]], model.left, atol=5e-6)
    np.testing.assert_allclose(jac[np.arange(30), model.edges[:, 1]], model.right, atol=5e-6)
    w = stresses(a)
    assert min(w) > 0 and np.linalg.norm(w @ a[:, :45]) < 3e-5
    np.testing.assert_allclose(w @ a[:, -3:], [0, 0, -1], atol=1e-12)
    basis = flexes(a)
    assert basis.shape == (46, 4)
    direct = analytic_response(model, scale.ravel(), w, basis)
    assert direct["symmetry_error"] < 1e-6
    fd = response(model, scale.ravel(), w, basis, 1e-9)
    np.testing.assert_allclose(direct["eigenvalues"], fd["eigenvalues"], rtol=0.005)
