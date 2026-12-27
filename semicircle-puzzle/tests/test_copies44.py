"""Double-check orbit compatibility, copy exchanges and coloring bounds."""

import time
from itertools import combinations

import numpy as np
import pytest

from semipack.geometry import PairTable, pair_clearance


@pytest.fixture
def modules(monkeypatch):
    monkeypatch.syspath_prepend("experiments")
    from r44c import cliques, search

    return cliques, search


def test_circulant_dictionary_and_assignment(modules):
    _, search = modules
    source = search.base(search.SOURCES[0])
    rotations = 5
    poses, cost = search.library(source, rotations)
    pairs = PairTable.upper(len(poses))
    gaps = pair_clearance(poses[:, :2], poses[:, 2], pairs)
    np.testing.assert_allclose(cost[pairs], np.minimum(0, gaps) ** 2, atol=1e-13)
    np.testing.assert_allclose(cost, cost.T, atol=1e-13)
    start, order = search.proposal(np.random.default_rng(4421), rotations)
    free = search.exchange(cost, start, order, True)
    fixed = search.exchange(cost, start, order, False)
    np.testing.assert_array_equal(fixed // (2 * rotations), np.arange(15))
    for result in (free, fixed):
        assert cost[np.ix_(result, result)].sum() <= cost[np.ix_(start, start)].sum() + 1e-12
    assert len(set(free // (2 * rotations))) < 15


def test_clique_enumeration_against_combinations(modules):
    cliques, _ = modules
    rng = np.random.default_rng(44)
    for k in range(1, 6):
        upper = np.triu(rng.random((12, 12)) < 0.58, 1)
        adjacency = upper | upper.T
        solver = cliques.Cliques(adjacency, time.process_time() + 5)
        actual = sorted(tuple(sorted(path)) for path in solver.visit((), (1 << 12) - 1, k))
        expect = [
            p
            for p in combinations(range(12), k)
            if all(adjacency[x, y] for x, y in combinations(p, 2))
        ]
        assert actual == expect


def test_distance_invariant_under_reflection_translation_and_permutation(modules):
    _, search = modules
    z = search.base(search.SOURCES[0])
    p = z[::-1].copy()
    p[:, 1:] *= -1
    p[:, :2] += (4.5, 7)
    np.testing.assert_allclose(search.fingerprint(z), search.fingerprint(p), atol=1e-13)
