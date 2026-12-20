"""Compare the compiled lattice constraint solver against exhaustive search."""

from itertools import product
from pathlib import Path
from runpy import run_path

import numpy as np
import pytest

PILOT = run_path(str(Path(__file__).resolve().parents[1] / "experiments" / "grid_csp.py"))
solve = PILOT["solve"]


def feasible(cost, pairs, left, right, limits, assignment):
    chosen = cost[np.arange(len(assignment)), assignment]
    i, j = pairs.T
    edges = np.arange(len(pairs))
    sums = left[edges, assignment[i]] + right[edges, assignment[j]]
    return np.all(chosen < 1e6) and np.all(sums <= limits)


def brute_force(cost, pairs, left, right, limits):
    n, k = cost.shape
    best = np.inf
    for assignment in product(range(k), repeat=n):
        chosen = np.array(assignment)
        if feasible(cost, pairs, left, right, limits, chosen):
            best = min(best, float(cost[np.arange(n), chosen].max()))
    return best


def test_grid_csp_matches_brute_force():
    rng = np.random.default_rng(701)
    n, k, batch = 4, 4, 64
    pairs = np.array([[1, 0], [1, 2], [0, 3], [2, 3], [3, 1]])
    m = len(pairs)
    cost = rng.uniform(-3, 3, size=(batch, n, k))
    cost[rng.random(cost.shape) < 0.15] = 1e6
    left = rng.integers(-3, 5, size=(batch, m, k)).astype(float)
    right = rng.integers(-3, 5, size=(batch, m, k)).astype(float)
    limits = rng.integers(-1, 4, size=m).astype(float)

    results = solve(cost, pairs, left, right, limits, max_nodes=10000)
    for b, assignment in enumerate(results):
        expected = brute_force(cost[b], pairs, left[b], right[b], limits)
        if np.isinf(expected):
            np.testing.assert_array_equal(assignment, -1)
        else:
            assert np.all(assignment >= 0)
            assert feasible(cost[b], pairs, left[b], right[b], limits, assignment)
            assert float(cost[b, np.arange(n), assignment].max()) == expected


def test_grid_csp_supports_last_bit_and_prunes_forbidden_costs():
    cost = np.full((2, 15, 32), 1e6)
    cost[:, :, -1] = 0.0
    cost[1, 4, -1] = 1e6
    pairs = np.array([[0, 14], [14, 4]])
    left = np.zeros((2, 2, 32))
    right = np.zeros_like(left)
    limits = np.zeros(2)
    results = solve(cost, pairs, left, right, limits, max_nodes=1)
    np.testing.assert_array_equal(results[0], 31)
    np.testing.assert_array_equal(results[1], -1)


def test_grid_csp_budget_and_floating_boundary():
    pairs = np.array([[0, 1]])
    cost = np.zeros((1, 2, 2))
    left = np.array([[[0.1, 0.5]]])
    right = np.array([[[0.2, 0.5]]])
    limits = np.array([0.3])
    np.testing.assert_array_equal(solve(cost, pairs, left, right, limits), -1)
    limits[0] = 0.1 + 0.2
    np.testing.assert_array_equal(solve(cost, pairs, left, right, limits, max_nodes=0), -1)
    np.testing.assert_array_equal(solve(cost, pairs, left, right, limits, max_nodes=1), 0)


def test_grid_csp_no_edges_and_bounded_search():
    cost = np.array([[[3, 0, 2], [0, 1, -2], [4, -1, 2]]], dtype=float)
    pairs = np.empty((0, 2), dtype=int)
    contributions = np.empty((1, 0, 3))
    limits = np.empty(0)
    result = solve(cost, pairs, contributions, contributions, limits, max_nodes=10)
    np.testing.assert_array_equal(result, [[1, 2, 1]])


def test_grid_csp_rejects_out_of_range_pairs():
    cost = np.zeros((1, 2, 2))
    pairs = np.array([[0, 2]])
    contributions = np.zeros((1, 1, 2))
    with pytest.raises(ValueError, match="distinct shapes"):
        solve(cost, pairs, contributions, contributions, [0])
