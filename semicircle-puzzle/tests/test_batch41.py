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
