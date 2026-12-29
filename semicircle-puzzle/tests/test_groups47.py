"""Independent checks for contact groups, rigid retraction and full release."""

from itertools import combinations

import numpy as np
import pytest

from semipack.geometry import PairTable, pair_clearance
from semipack.model import pack


@pytest.fixture
def mod(monkeypatch):
    monkeypatch.syspath_prepend("experiments")
    from r47c import groups47

    return groups47


def test_group_masks_are_all_connected_triples(mod):
    z = mod.sources()["h"]
    edges = pair_clearance(z[:, :2], z[:, 2], mod.PAIRS) <= 1e-4
    graph = np.zeros((15, 15), int)
    graph[mod.PAIRS.i[edges], mod.PAIRS.j[edges]] = 1
    triples = {
        sum(1 << i for i in key)
        for key in combinations(range(15), 3)
        if graph[np.ix_(key, key)].sum() >= 2
    }
    levels = mod.groups(z)
    assert len(levels[0]) == 28
    assert len(levels[1]) == len(triples)
    assert set(levels[1]) == triples
    for k, masks in enumerate(levels, 2):
        assert all(int(mask).bit_count() == k for mask in masks)
        assert len(masks) == len(set(masks))


def test_group_jacobian_matches_finite_rigid_step(mod):
    rng = np.random.default_rng(47)
    z = mod.sources()["a"]
    x = pack(z[:, :2], z[:, 2], mod.RADIUS)
    ids = np.array([0, 2, 4, 7, 14])
    a, cols, center = mod.jacobian(z[:, :2], ids)
    d = rng.normal(size=a.shape[1])

    def evaluate(scale):
        y = mod.move(x, ids, center, d[-3:-1] * scale, d[-1] * scale)
        y[cols] += d[:-3] * scale
        return y

    numeric = (evaluate(1e-6) - evaluate(-1e-6)) / 2e-6
    np.testing.assert_allclose(numeric[:-1], a @ d, atol=2e-9)
    assert numeric[-1] == 0


def test_preliminary_projection_preserves_group_rigidly(mod):
    refs = mod.sources()
    z = refs["k"].copy()
    ids = np.array([2, 4, 7, 9])
    z[ids] = refs["a"][ids]
    q, err = mod.project(z, ids, True)
    after = mod.layout(q)
    assert err >= 0
    assert q[-1] == mod.RADIUS
    before = pair_clearance(z[ids, :2], z[ids, 2], PairTable.upper(len(ids)))
    actual = pair_clearance(after[ids, :2], after[ids, 2], PairTable.upper(len(ids)))
    np.testing.assert_allclose(actual, before, atol=1e-11)
    angle = mod.wrap(after[ids, 2] - z[ids, 2])
    np.testing.assert_allclose(angle, angle[0], atol=1e-12)
    free = mod.layout(mod.project(z, ids, False)[0])
    free_gaps = pair_clearance(free[ids, :2], free[ids, 2], PairTable.upper(len(ids)))
    assert abs(free_gaps - before).max() > 0.01


def test_both_mirror_families_are_distinct(mod):
    refs = mod.sources()
    for u, v in combinations(refs.values(), 2):
        assert abs(mod.fingerprint(u) - mod.fingerprint(v)).max() > 0.04


def test_connected_donor_after_reflection_and_assignment(mod):
    from r47c.check47 import donor_edges

    z = mod.sources()["k"]
    perm = np.random.default_rng(4722).permutation(15)
    donor = mod.apply(z, -1, 1.24, perm.tolist())
    for level in mod.groups(z):
        mask = int(level[len(level) // 2])
        mapped = int(((mask >> perm) & 1) @ (1 << np.arange(15)))
        orig = donor_edges(z, mask)
        remap = donor_edges(donor, mapped)
        original_edges = {(int(mod.PAIRS.i[i]), int(mod.PAIRS.j[i])) for i in orig}
        mapped_edges = {
            tuple(sorted((int(perm[mod.PAIRS.i[i]]), int(perm[mod.PAIRS.j[i]])))) for i in remap
        }
        assert original_edges == mapped_edges
        assert len(original_edges) >= mask.bit_count() - 1


def test_paired_edge_counts_exclude_one_sided_failures(mod):
    from r47c.check47 import compare

    def row(mode, kept, gap):
        return {
            "mode": mode,
            "success": gap > 0,
            "min_clearance": gap,
            "different": False,
            "radius": 3.0,
            "donor_edges": 5,
            "retained_edges": kept,
            "signature": ("x", 30, 10),
        }

    data = [row("free", 3, 1), row("rigid", 4, 1), row("free", 5, -1), row("rigid", 2, 1)]
    stats, chosen = compare(data, {})
    assert not chosen
    assert stats["matched"]["donor_edges"] == 5
    assert stats["matched"]["rigid_keeps_more"] == 1
    assert stats["rigid"]["edges_retained_in_pairs"] == 4
    assert stats["free"]["edges_retained_in_pairs"] == 3


def test_switch_comparison_removes_nonzero_centers(mod):
    from r47c.switch47 import centered, match

    z = mod.sources()["a"]
    perm = np.random.default_rng(4721).permutation(15).tolist()
    direct = mod.apply(z, 1, 0.31, perm)
    mirror = mod.apply(z, -1, -1.26, perm)
    target = np.where((np.arange(15) % 3 == 0)[:, None], mirror, direct)
    shift = np.array([2.0, -0.7])
    target[:, :2] += shift
    q = centered({"placements": target.tolist(), "center": shift.tolist()})
    rec = match(z, q)
    assert rec["match"]
    assert rec["maximum_error"] < 1e-12
