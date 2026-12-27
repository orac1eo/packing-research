"""Check the projected volume, rotation convention and ranking schedule."""

import sys

import numpy as np
import pytest


@pytest.fixture
def volume_module(monkeypatch):
    for folder in (
        "",
        "r14b",
        "r15",
        "r17b",
        "r19",
        "r21",
        "r23",
        "r24",
        "r25",
        "r26",
        "r27",
        "r28",
        "r29",
        "r30",
        "r35",
        "r36",
        "r37",
        "r38",
        "r39",
        "r40",
    ):
        monkeypatch.syspath_prepend("experiments/" + folder)
    monkeypatch.syspath_prepend(".cache/r14-geometry")
    pytest.importorskip("flint")
    # The standalone round 18 and round 36 scripts each import "alternate".
    # Keep this experiment's module cache local to the fixture.
    previous = sys.modules.pop("alternate", None)
    try:
        import volume40

        yield volume40
    finally:
        sys.modules.pop("alternate", None)
        if previous is not None:
            sys.modules["alternate"] = previous


def test_coupled_rotation(volume_module):
    m = volume_module
    angle = 2137960
    z = np.arange(31)
    rotation = m.rotation31(angle)
    np.testing.assert_allclose(rotation.T @ rotation, np.eye(31), atol=1e-13)
    direct = (m.EMBED @ z).reshape(15, 3)
    direct[:, :2] = direct[:, :2] @ m.rotations(angle)[0].T
    np.testing.assert_allclose(m.EMBED @ rotation @ z, direct.ravel(), atol=1e-13)


@pytest.mark.parametrize("k", [0, 1])
def test_budget_and_inverse(volume_module, k):
    m = volume_module
    g = m.Paired(k)
    rows, inv, constant, h = m.tangent(g, k)
    assert len(rows) == 30 and np.linalg.eigvalsh(h).min() > 0
    assert np.isfinite(constant)
    hard = g.w[rows, None] * g.a[rows, :45] @ m.EMBED
    hard -= hard.mean(axis=0)
    soft = np.linalg.cholesky(h).T @ g.modes.T @ m.EMBED / m.SCALE
    np.testing.assert_allclose(inv @ np.vstack([hard, soft]), np.eye(31), atol=2e-11)
    pool = np.load(m.SOURCE, mmap_mode="r")[[0, 2044, 41233]]
    center, s = m.evaluate(g, k, pool, rows, inv)[0]
    assert center.shape == (3, 31)
    expected = (m.LEADER - g.model.state.radius) * 1e6 - g.price(pool)
    np.testing.assert_allclose(s, expected, atol=0.0001, rtol=0)
    scores, extra, _, _ = m.score(g, k, pool)
    assert np.isfinite(extra).all()
    np.testing.assert_allclose(scores[:, 0], constant + 30 * np.log(s))


def test_exact_support_and_lost_radial_membership(monkeypatch, tmp_path):
    import json
    from pathlib import Path

    monkeypatch.syspath_prepend("experiments/r40")
    from equality40 import FILES, certify

    assert certify(FILES[0])["rho_squared"] == certify(FILES[1])["rho_squared"]
    grid = json.loads(Path(FILES[1]).read_bytes())
    grid[2]["theta"] += 3.141593
    altered = tmp_path / "changed.json"
    altered.write_text(json.dumps(grid))
    with pytest.raises(AssertionError):
        certify(altered)
