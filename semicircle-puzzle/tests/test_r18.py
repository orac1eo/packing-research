"""Compare the runner-up kernel with a direct cost scan at the cheapest new frame."""

from itertools import product

import numpy as np
import pytest


def test_alternate_price(monkeypatch):
    for path in (
        "experiments",
        "experiments/r14b",
        "experiments/r15",
        "experiments/r17b",
        "experiments/r18",
        ".cache/r14-geometry",
    ):
        monkeypatch.syspath_prepend(path)
    pytest.importorskip("flint")
    from alternate import OUT, POOL, alternatives
    from bank import RADIUS, dual_coefficients, make_model, priorities

    runner = np.load(OUT / "pool.npy", mmap_mode="r")[0]
    entries = np.load(POOL)
    primary = entries[entries[:, 0] == runner[0]]
    assert len(primary) == 1
    np.testing.assert_allclose(alternatives(primary)[0], runner[1:], atol=1e-12)
    model = make_model()
    poses = model.state.placements
    rows = priorities(model, RADIUS)
    t = poses[1, 2] - runner[0] * 1e-6
    c, s = np.cos(t), np.sin(t)
    R = np.array([[c, -s], [s, c]])
    raw = (poses[[2, 8, 11, 9], :2] - poses[1, :2]) @ R * 1e6
    options = np.array(list(product(range(-2, 3), repeat=2)))
    delta = (np.rint(raw)[:, None] - raw[:, None] + options) @ R.T
    angle = ((poses[9, 2] - t + np.pi) % (2 * np.pi) - np.pi) * 1e6
    i, j, k = np.indices((25, 25, 25)).reshape(3, -1)
    p2, p8, p11 = delta[0, i], delta[1, j], delta[2, k]
    wall = np.vstack(
        [
            np.ones(len(i)),
            *(RADIUS - p @ row[:2] for p, row in zip([p2, p8, p11], rows[2:5], strict=True)),
        ]
    )
    base = np.max(dual_coefficients(rows) @ wall, axis=0)

    def loss(z, point, tilt=0):
        x, y, h, b, w = rows[z]
        slack = b - point[..., 0] * x - point[..., 1] * y - h * tilt
        return np.where(slack >= -0.00005, w * slack, np.inf)

    base += loss(5, p8) + loss(6, p11)
    scores = []
    for q in delta[3]:
        fixed = base + loss(9, p11 - q) + loss(10, p2 - q)
        for turn in range(-2, 3):
            h = np.rint(angle) - angle + turn
            cost = fixed + loss(7, q, h) + loss(8, p8 - q, h)
            scores.extend(np.partition(cost, 1)[:2])
    assert sorted(scores)[:2] == pytest.approx([primary[0, 1], runner[1]], abs=1e-8)
