"""Check physical coordinates and all extended-window prices independently of the scan."""

from itertools import combinations

import numpy as np
import pytest


def prepare(monkeypatch):
    for directory in (
        "experiments",
        "experiments/r14b",
        "experiments/r15",
        "experiments/r17b",
        "experiments/r19",
        "experiments/r20",
        ".cache/r14-geometry",
    ):
        monkeypatch.syspath_prepend(directory)
    pytest.importorskip("flint")


def test_price_on_whole_bank(monkeypatch):
    prepare(monkeypatch)
    from bank import RADIUS, make_model, priorities
    from wide import WIDE

    pool = np.load(WIDE)
    assert np.all(np.max(np.abs(pool[:, 2:10]), axis=1) > 2)
    assert len(pool) == len(np.unique(pool[:, 0]))
    m = make_model()
    rows = priorities(m, RADIUS)
    p = m.state.placements
    t = p[1, 2] - pool[:, 0] * 1e-6
    c, s = np.cos(t), np.sin(t)
    R = np.stack((c, -s, s, c), axis=1).reshape(-1, 2, 2)
    raw = ((p[[2, 8, 11, 9], :2] - p[1, :2]) * 1e6) @ R
    shifts = (np.rint(raw) - raw + pool[:, 2:10].reshape(-1, 4, 2)) @ R.transpose(0, 2, 1)
    angle = ((p[9, 2] - t + np.pi) % (2 * np.pi) - np.pi) * 1e6
    dt = np.rint(angle) - angle + pool[:, 10]
    p2, p8, p11, q = shifts.transpose(1, 0, 2)
    pair = np.stack((p8, p11, q, p8 - q, p11 - q, p2 - q), axis=1)
    # Only the two flat contacts carry tilt in the round 15 ranking.
    slack = rows[5:, 3] - np.einsum("bij,ij->bi", pair, rows[5:, :2])
    slack[:, 2:4] -= dt[:, None] * rows[7:9, 2]
    neglected = dt * (rows[9:, 2] @ rows[9:, 4])
    assert np.max(abs(neglected)) < 6e-7
    assert slack.min() > -0.000051
    # Solve the primal two-variable translation problem at every intersection.
    normals = rows[:5, :2]
    u = np.full((len(pool), 5), RADIUS)
    u[:, 2:] -= np.einsum("bij,ij->bi", shifts[:, :3], normals[2:])
    value = np.full(len(u), np.inf)
    for cut in combinations(range(5), 2):
        x = u[:, list(cut)] @ np.linalg.inv(normals[list(cut)]).T
        room = u - x @ normals.T
        value = np.minimum(value, np.where(room.min(axis=1) > -1e-9, room @ rows[:5, 4], np.inf))
    np.testing.assert_allclose(value + slack @ rows[5:, 4], pool[:, 1], atol=1e-8, rtol=0)


def test_same_offsets_give_same_frame(monkeypatch):
    prepare(monkeypatch)
    from slices import Slices
    from wide import POOL, Extended, Fourth

    model = Extended(405, 0.007, 865)
    angle = np.load(POOL, mmap_mode="r")[37611]
    codes = angle[2:6].astype(int)
    offsets = np.column_stack((codes // 5, codes % 5)) - 2
    wider = np.r_[angle[:2], offsets.ravel(), angle[6]]
    old = Slices.fixed(model, angle)
    for a, b in zip(old, model.fixed(wider), strict=True):
        np.testing.assert_allclose(a, b, atol=1e-10, rtol=0)
    for sign in (-1, 1):
        base = np.zeros((15, 3))
        base[3, 2] = 3141593 * sign
        (fourth,) = Fourth.angles(base, 1)
        assert fourth[0] not in {x[0] for x in Slices.angles(base, 3)}
