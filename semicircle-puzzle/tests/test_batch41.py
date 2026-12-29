"""Regression checks on variable tilt schedules and the batched search."""

import sys

import numpy as np
import pytest


@pytest.fixture
def batch_module(monkeypatch):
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
        "r41",
        "r42",
        "r43",
    ):
        monkeypatch.syspath_prepend("experiments/" + folder)
    monkeypatch.syspath_prepend(".cache/r14-geometry")
    pytest.importorskip("flint")
    # The standalone round 18 and round 36 scripts each import "alternate".
    # Keep this experiment's module cache local to the fixture.
    previous = sys.modules.pop("alternate", None)
    try:
        import batch41

        yield batch41
    finally:
        sys.modules.pop("alternate", None)
        if previous is not None:
            sys.modules["alternate"] = previous


@pytest.mark.parametrize("k", [0, 1])
def test_batch_matches_individual_tilts(batch_module, k):
    from pilot40 import Shell, config
    from priority41 import input_bank

    g = Shell(k, 390, 1150)
    cfg = config(4001 + k)
    g.pad[:] = 0.0028
    g.pad[g.fixed_pairs] = 0.00035
    controls = 36918 if k else 1773
    rows = np.load(input_bank(k), mmap_mode="r")[[controls, 10, 1844]]
    tasks = np.repeat(rows, 6, axis=0)
    tasks[:, 10] = np.tile(np.arange(6), len(rows))
    cfg["target"] = 2.948526931499013 if k else 2.948526951268147
    stats, hits = batch_module.complete(g, tasks, cfg)
    g.last = None
    expected = []
    for j, row in enumerate(rows):
        for t, n, h, poses in g.candidates(
            row[:10], cfg["target"], cfg["radius"], cfg["limit"], 6, cfg["reuse"]
        ):
            idx = 6 * j + t
            assert list(stats[idx]) == [n, h]
            expected.extend((idx, pose) for pose in poses)
    assert len(expected) == len(hits) > 0
    for (i, p), (j, q) in zip(expected, hits, strict=True):
        assert i == j
        np.testing.assert_array_equal(p, q)


def test_partition_keeps_exact_task_identity(batch_module):
    from pilot41 import parameters, schedule
    from priority41 import input_bank

    bank = np.load(input_bank(1), mmap_mode="r")
    rank = np.random.default_rng(4101).permutation(1403).astype(np.int32)
    covered = []
    for seed in (4104, 4105, 4106):
        cfg = parameters(seed)
        cfg["block"] = 613
        for tasks, positions in schedule(bank, rank, cfg):
            covered.extend(positions.tolist())
            np.testing.assert_array_equal(tasks[:, :10], bank[rank[positions] // 6, :10])
            np.testing.assert_array_equal(tasks[:, 10], rank[positions] % 6)
    assert sorted(covered) == list(range(len(rank)))


def test_rejects_bad_native_shape(batch_module):
    with pytest.raises(ValueError):
        batch_module.solve([np.ones((1, 31, 30))] * 6, 100, 0.05, 200)


def test_inconsistent_angle_cycle_needs_branching(batch_module):
    from angles42 import core, solve

    different = ~np.eye(2, dtype=bool)
    edges = [(0, 1, different), (1, 2, different), (0, 2, different)]
    domains = np.ones((3, 2), dtype=bool)
    assert solve(edges, domains) is None
    assert len(core(edges, domains)) == 3
    assert solve(edges[:-1], domains).tolist() == [0, 1, 0]
    assert domains.all()


def test_metric_moments_on_opposite_isotropic_contacts(batch_module):
    from metric42 import covariance, inverse_root

    # For an isotropic loss +r², the variance is 30/31 in the chosen units.
    eye = np.eye(2)
    values = np.zeros((30, 2, 2))
    values[:2] = [eye, -eye]
    cov, drift = covariance(values)
    assert drift[0] == pytest.approx(1 / 31)
    assert cov[0, 0] == pytest.approx(1 + 30 / 31)
    assert cov[0, 1] == pytest.approx(-30 / 31)
    transform = inverse_root(cov)
    np.testing.assert_allclose(transform @ cov @ transform, np.eye(30), atol=1e-13)
    shifted, new_drift = covariance(values + 2 * eye)
    np.testing.assert_allclose(new_drift, drift, atol=1e-13)
    np.testing.assert_allclose(shifted, cov, atol=1e-13)


def test_projected_search_matches_controls_and_ignores_metadata(batch_module):
    from domains43 import polytope, scan
    from filter43 import contains, price
    from pilot41 import Shell, input_bank
    from scan43 import LIMIT, PAD

    g = Shell(0)
    raw, vertices = polytope(g, LIMIT, PAD)
    controls = np.load(input_bank(0), mmap_mode="r")[:10]
    scores, offsets = price(g, raw, controls)
    plain, delta = price(g, raw, controls[:, :10])
    np.testing.assert_array_equal(scores, plain)
    np.testing.assert_array_equal(offsets, delta)
    assert max(scores) < LIMIT
    for row in controls:
        angle = int(row[0])
        trials, counts = scan(raw, vertices, angle, angle + 1)
        assert counts[0] == 1
        assert contains(trials, row[None]).item()


def test_rotating_support_covers_entire_bin(batch_module):
    from domains43 import planes, turn

    v = np.random.default_rng(43).normal(size=(12, 9))
    basis, inverse, bounds, _ = planes(v, 2100000, 0.0025)
    np.testing.assert_array_equal(basis @ inverse, np.eye(9))
    for angle in np.linspace(2097500, 2102500, 17):
        z = turn(v, angle) @ basis.T
        assert (z @ bounds[:, :-1].T <= bounds[:, -1]).all()


def test_contact_bias_preserves_slack_and_length(batch_module):
    from bias43 import CONTACTS, shift
    from paired import FIXED
    from pilot41 import Shell

    g = Shell(0)
    for pairs in CONTACTS.values():
        vector = shift(g, pairs, 0.021)
        assert np.linalg.norm(vector) == pytest.approx(0.021)
        assert vector.sum() == pytest.approx(0)
        assert (vector[g.fixed_pairs + FIXED] == 0).all()
        assert [tuple(x) for x in g.model.edges[vector[:30] > 0]] == pairs


def test_translation_metric_leaves_every_other_direction_unchanged(batch_module, monkeypatch):
    monkeypatch.syspath_prepend("experiments/r44")
    from float44 import metric
    from paired import FIXED
    from pilot41 import Shell

    model = Shell(1)
    m = metric(model.a, model.w, 0.5)
    eig = np.linalg.eigvalsh(m)
    np.testing.assert_allclose(eig, [0.5] * 2 + [1] * 39, atol=1e-12)
    free_motion = model.a[:, 45:47] * model.w[:, None]
    free_motion[:30] = 0
    free_motion[FIXED] = 0
    np.testing.assert_allclose(m @ free_motion, 0.5 * free_motion, atol=1e-12)
    unchanged = list(range(30)) + FIXED
    np.testing.assert_allclose(m[unchanged], np.eye(41)[unchanged], atol=1e-12)


def test_qr_order_keeps_the_integer_lattice(batch_module, monkeypatch):
    monkeypatch.syspath_prepend("experiments/r46")
    from order46 import reverse_dual

    basis = np.random.default_rng(4600).normal(size=(14, 9))
    transform = reverse_dual(basis)
    np.testing.assert_array_equal(transform, np.rint(transform))
    inverse = np.rint(np.linalg.inv(transform))
    np.testing.assert_array_equal(transform @ inverse, np.eye(9))
    np.testing.assert_allclose((basis @ transform) @ inverse, basis, atol=1e-11)


def test_partial_norm_budget_does_not_persist_to_descendants(batch_module):
    # Same full distance. The two searches encounter the large coordinate at opposite ends.
    kernel = batch_module
    n = kernel.N
    r = np.tile(np.eye(n), (2, 1, 1))
    target = np.zeros((2, n))
    target[0, 0] = target[1, -1] = 0.3
    arrays = (
        r,
        target,
        np.zeros((2, n, 85)),
        np.ones((2, 85)),
        np.zeros((2, n + 1, 2)),
        np.zeros((30, 5)),
    )
    stats, hits = kernel.solve(arrays, 2000, 0.42, 1000)
    assert stats[:, 1].tolist() == [1, 1]
    np.testing.assert_array_equal(hits, 0)
    for offset in (8, 31):
        stats, _ = kernel.solve(arrays, 2000, 0.42, 1000, offset)
        assert stats[:, 1].tolist() == [1, int(offset == 31)]
    with pytest.raises(ValueError):
        kernel.reserves(0.42, -1)


def test_contact_residual_recovery(batch_module, monkeypatch):
    """Each shifted observation has exactly the same physical slacks."""
    import json

    for folder in ("r44", "r45", "r45b", "r46", "r48"):
        monkeypatch.syspath_prepend("experiments/" + folder)
    from caps48 import config, shell
    from check48 import PRIOR, central, replay

    cfg = config(4801)
    g = shell(cfg)
    np.testing.assert_allclose(g.directions.sum(axis=1), 0.0, atol=1e-15)
    assert len(g.rows) == len(set(g.rows)) == 30
    assert not set(g.rows).intersection(g.fixed_pairs)
    case = next(c for c in json.loads(PRIOR.read_bytes())["records"] if c["branch"] == 0)
    result = replay(case, g, central(cfg), cfg)
    assert result["error"] < 1e-8
    assert result["results"][1]["matches"] >= 1
