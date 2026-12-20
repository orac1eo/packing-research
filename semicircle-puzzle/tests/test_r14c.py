"""Check the robust linear certificate and an independent finite profile."""

import json
import math
from itertools import product

import numpy as np
import pytest


def test_uncertain_contact_projection(monkeypatch):
    monkeypatch.syspath_prepend("experiments")
    from r14c_mobility import PROOF, verify

    data = json.loads(PROOF.read_text())
    caps = verify(data)["projected_coordinate_bounds_units_1e-12"]
    assert max(caps[:-1]) <= 61_000_000
    assert caps[-1] <= 28_000_000
    data["multipliers"][0] = [0] * 42
    with pytest.raises(ValueError, match="Projection certificate failed"):
        verify(data)


def test_profile_at_selected_anchor(monkeypatch):
    monkeypatch.syspath_prepend("experiments")
    from r14c import make_model, priorities, shortlist

    model = make_model()
    rows = priorities(model, 0.455)
    index, value, dx, dy = shortlist(model, 0.455, 3000)[0]
    assert value < 0.25
    poses = model.state.placements
    t = poses[1, 2] - index * 1e-6
    c, s = math.cos(t), math.sin(t)
    rotation = np.array([[c, -s], [s, c]])
    x = (poses[[2, 8, 11, 9], :2] - poses[1, :2]) * 1e6 @ rotation
    patch = list(product(range(-2, 3), repeat=2))
    p2, p8, p11, p9 = (np.rint(x[:, None]) - x[:, None] + patch) @ rotation.T
    theta = math.remainder(poses[9, 2] - t, math.tau) * 1e6
    offset = np.array([dx, dy])

    def loss(j, p, angle=0):
        slack = rows[j, 3] - p @ rows[j, :2] - angle * rows[j, 2]
        return np.where(slack >= -5e-5, rows[j, 4] * (slack + slack**2), np.inf)

    # Exhaust the separator state and independently minimize each satellite.
    best = np.inf
    for q in p9:
        fixed = loss(0, offset) + loss(1, offset)
        fixed += min(loss(2, p2 + offset) + loss(10, p2 - q))
        fixed += min(loss(4, p11 + offset) + loss(6, p11) + loss(9, p11 - q))
        for a in np.rint(theta) - theta + np.arange(-2, 3):
            branch = min(loss(3, p8 + offset) + loss(5, p8) + loss(8, p8 - q, a))
            best = min(best, fixed + loss(7, q, a) + branch)
    assert value == pytest.approx(best, abs=1e-8)
