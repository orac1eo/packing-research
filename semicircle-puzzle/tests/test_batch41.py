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
