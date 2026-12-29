"""Check independent rigid assignment, crossing costs and preliminary contact fits."""

import numpy as np
import pytest

from semipack.geometry import pair_clearance
from semipack.model import pack


@pytest.fixture
def modules(monkeypatch):
    monkeypatch.syspath_prepend("experiments")
    from r45a import align45, exchange45

    return align45, exchange45


def test_alignment_reverses_pose_permutation_and_reflection(modules):
    align, _ = modules
    z = align.references()["a"]
    perm = np.random.default_rng(17).permutation(15).tolist()
    q = align.apply(z, -1, 0.643, perm)
    fits = list(align.assignments(z, q, -1, 0.35))
    phi, mapping = next((p, m) for p, m in fits if m == np.argsort(perm).tolist())
    recovered = align.apply(q, -1, phi, mapping)
    np.testing.assert_allclose(recovered[:, :2], z[:, :2], atol=1e-13)
    np.testing.assert_allclose(align.wrap(recovered[:, 2] - z[:, 2]), 0.0, atol=1e-13)
    np.testing.assert_array_equal(align.contacts(z), align.contacts(recovered))


def test_directed_cut_cost_including_reverse_exchanges(modules):
    align, search = modules
    a, b = list(align.references().values())[::2]
    bodies = [0, 2, 7, 9]
    codes = search.masks(bodies)
    assert len(set(codes)) == 2 ** len(bodies) - 1
    codes = np.r_[codes, codes ^ 32767]
    losses = search.cut_loss(a, b, codes)
    for mask, loss in zip(codes, losses, strict=True):
        z = search.exchange(a, b, mask)
        gaps = pair_clearance(z[:, :2], z[:, 2], align.PAIRS)
        assert loss == pytest.approx(np.minimum(gaps, 0.0) @ np.minimum(gaps, 0.0), abs=1e-12)


def test_shared_equations_close_open_contacts(modules):
    align, search = modules
    z = align.references()["a"]
    # With extra room the unforced placement need not move.
    x = pack(1.0004 * z[:, :2], z[:, 2], 2.96)
    ids = np.flatnonzero(align.contacts(z)[:105]).tolist()
    free, slack = search.project(x, ids, False)
    fixed, forced = search.project(x, ids, True)
    np.testing.assert_allclose(x, free, atol=1e-12)
    assert fixed[-1] == x[-1]
    assert forced < 0.05 * slack


def test_spin_moves_angles_without_moving_centroids(modules):
    align, search = modules
    z = align.references()["b"]
    q = search.spin(z, [0, 1, 2, 3], 4502, 12)
    assert np.any(q[:, 2] != z[:, 2])
    np.testing.assert_allclose(align.moments(q)[0], align.moments(z)[0], atol=1e-13)
    np.testing.assert_array_equal(q[4:], z[4:])


@pytest.mark.parametrize("along", [0.58, -0.75])
def test_endpoint_slacks_and_gradients_at_near_opposition(modules, along):
    align, _ = modules
    from r45a import polish45

    z = align.references()["a"]
    z[0], z[1] = (0, 0, 0), (-0.00003, along, np.pi + 0.0002)
    x = pack(z[:, :2], z[:, 2], 3.0)
    ids, s = polish45.opposed(x)
    pick = ids == 0
    assert pick.sum() == 1
    params = (ids[pick], s[pick])
    slacks, jac = polish45.smooth(x, *params)
    expected = pair_clearance(z[:, :2], z[:, 2], align.PAIRS)[0] - polish45.MARGIN
    assert min(slacks[0], slacks[-1]) == pytest.approx(expected, abs=1e-12)
    for axis in [0, 1, 15, 16, 30, 31]:
        delta = np.eye(46)[axis] * 1e-7
        hi = polish45.smooth(x + delta, *params)[0]
        lo = polish45.smooth(x - delta, *params)[0]
        numeric = (hi - lo) / 2e-7
        np.testing.assert_allclose(numeric[[0, -1]], jac[[0, -1], axis], atol=1e-8)


def test_grid_frame_reversal_matches_independent_clearances(modules):
    align, _ = modules
    from r45a import grid45

    z = align.references()["b"]
    poses, back = grid45.phases(z, np.random.default_rng(45).random((13, 3)))
    assert np.max(abs(back[:, :, 2] - z[:, 2])) <= 5.00001e-7
    assert np.max(np.linalg.norm(back[:, :, :2] - z[:, :2], axis=2)) <= 7.08e-7
    for a, b in zip(poses, back, strict=True):
        np.testing.assert_allclose(
            pair_clearance(a[:, :2], a[:, 2], align.PAIRS),
            pair_clearance(b[:, :2], b[:, 2], align.PAIRS),
            atol=1e-12,
        )


def test_continue_strict_exchange_preserves_contacts_and_gauge(modules):
    import json

    align, _ = modules
    from r45a import flex45, grid45, polish45

    fits = json.loads((polish45.POLISH / "survivors.json").read_text())["fits"]
    row = min((r for r in fits if r["mode"] == "fixed"), key=lambda r: r["radius"])
    z = np.array(row["placements"])
    z[:, :2] -= np.array(row["center"])
    report = grid45.support(z, row["radius"])
    assert report["active_rank"] == 44
    assert report["linear_nullity_without_rotation"] == 1
    assert report["stationarity_residual"] < 1e-7
    chart = flex45.Chart(z, row["radius"])
    active = np.array(report["active_indices"])
    t = chart.tangent(chart.x, active, np.eye(46)[0])
    assert abs(t[-1]) < 1e-7
    for ds in (-0.005, 0.005):
        trial = chart.correct(chart.x + ds * t, active, t)
        assert chart.gauge @ (trial - chart.x) == pytest.approx(0, abs=1e-10)
        assert t @ (trial - chart.x) == pytest.approx(ds, abs=1e-10)
        assert abs(chart.gaps(trial)[0][active]).max() < 3e-10
        q = flex45.layout(trial)
        assert pair_clearance(q[:, :2], q[:, 2], align.PAIRS).min() > 0
