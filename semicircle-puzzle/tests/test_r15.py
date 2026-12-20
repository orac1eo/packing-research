"""Verify the profiled translation cost and the selected five-center grid state."""

import numpy as np
import pytest
from scipy.optimize import linprog


def test_wall_price_against_primal(monkeypatch):
    monkeypatch.syspath_prepend("experiments")
    monkeypatch.syspath_prepend("experiments/r15")
    from bank import RADIUS, dual_coefficients, make_model, priorities

    rows = priorities(make_model(), RADIUS)
    dual = dual_coefficients(rows)
    normals, weights = rows[:5, :2], rows[:5, 4]
    for offsets in np.random.default_rng(15).normal(size=(20, 3)):
        u = np.r_[RADIUS, RADIUS, offsets]
        result = linprog(-weights @ normals, A_ub=normals, b_ub=u, bounds=(None, None))
        assert result.success
        assert max(dual @ np.r_[1, offsets]) == pytest.approx(weights @ u + result.fun, abs=1e-10)


def test_saved_profile_price(monkeypatch):
    monkeypatch.syspath_prepend("experiments")
    monkeypatch.syspath_prepend("experiments/r15")
    from bank import RADIUS, ROOT, dual_coefficients, make_model, priorities

    model = make_model()
    poses = model.state.placements
    rows = priorities(model, RADIUS)
    dual = dual_coefficients(rows)
    for a in np.load(ROOT / "pool.npy", mmap_mode="r")[[0, 37611, 80000]]:
        t = poses[1, 2] - a[0] * 1e-6
        c, s = np.cos(t), np.sin(t)
        R = np.array([[c, -s], [s, c]])
        raw = (poses[[2, 8, 11, 9], :2] - poses[1, :2]) @ R * 1e6
        offset = np.array([divmod(int(i), 5) for i in a[2:6]]) - 2
        p2, p8, p11, q = (np.rint(raw) - raw + offset) @ R.T
        theta = ((poses[9, 2] - t + np.pi) % (2 * np.pi) - np.pi) * 1e6
        tilt = np.rint(theta) - theta + a[6]
        u = RADIUS - np.sum(rows[2:5, :2] * [p2, p8, p11], axis=1)
        pair = rows[5:]
        errors = np.array([p8, p11, q, p8 - q, p11 - q, p2 - q])
        slack = pair[:, 3] - np.sum(pair[:, :2] * errors, axis=1)
        # Only the two dominant angular terms enter the five-center proxy.
        slack[2:4] -= pair[2:4, 2] * tilt
        assert min(slack) >= -0.000051
        assert max(dual @ np.r_[1, u]) + slack @ pair[:, 4] == pytest.approx(a[1], abs=1e-8)


def test_support_certificate(monkeypatch):
    import json
    from fractions import Fraction

    monkeypatch.syspath_prepend("experiments")
    from r15_support import FILE, certify

    poses = json.loads(FILE.read_text(), parse_float=Fraction, parse_int=Fraction)
    center, weights, _ = certify(poses)
    assert sum(weights) == 1 and min(weights) > 0
    assert float(center[0]) == pytest.approx(1.85374353e-5, abs=1e-12)
    poses[2]["theta"] += 3
    with pytest.raises(ValueError, match="angular margin"):
        certify(poses)
    poses[2]["theta"] -= 3
    poses[1]["theta"] += 3
    with pytest.raises(ValueError, match="Containment"):
        certify(poses)
