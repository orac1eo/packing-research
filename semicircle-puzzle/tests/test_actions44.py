"""Check reflection composition and the branch-and-bound losses independently."""

import json
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def actions(monkeypatch):
    monkeypatch.syspath_prepend("experiments/r44")
    import actions44

    return actions44


def reference():
    source = Path("experiments/runs/r36a_strict/a.json")
    return np.array(
        [[p[key] for key in ("x", "y", "theta")] for p in json.loads(source.read_bytes())]
    )


def test_product_is_rotation_and_reflections_are_involutions(actions):
    z = reference()
    a, b = 0.9, -1.2
    first = actions.transform(z, a, True)
    np.testing.assert_allclose(actions.transform(first, a, True), z, atol=1e-14)
    product = actions.transform(first, b, True)
    np.testing.assert_allclose(product, actions.transform(z, b - a, False), atol=1e-14)


def test_mask_matches_physical_pair_losses(actions):
    z = reference()
    n = 12
    tables = actions.tables(z, n)
    a = 5
    codes, scores, _ = actions.solve(tables, a, 4, 1.0)
    assert (codes >= 0).any()
    for b in np.flatnonzero(codes >= 0):
        code = int(codes[b])
        mid, final = actions.apply(z, a * 2 * np.pi / n, b * 2 * np.pi / n, code)
        assert actions.gaps(mid).min() < -0.025
        assert code & 3 == 0
        assert len(set((code >> (2 * np.arange(15))) & 3)) >= 3
        assert np.sum(np.minimum(actions.gaps(final), 0) ** 2) == pytest.approx(
            scores[b], abs=1e-10
        )


def test_one_axis_bound_against_all_subsets(actions):
    table = actions.tables(reference(), 8)
    codes, scores, _ = actions.solve(table, 3, 2, 25.0)
    subset = (np.arange(0, 2**15, 2)[:, None] >> np.arange(15)) & 1
    size = subset.sum(axis=1)
    subset = subset[(size >= 3) & (size <= 12)]
    i, j = np.triu_indices(15, 1)
    losses = np.minimum(table[0][3, i, j], 0) ** 2
    best = ((subset[:, i] != subset[:, j]) @ losses).min()
    assert codes[0] >= 0
    assert scores[0] == pytest.approx(best, abs=1e-10)
    with pytest.raises(ValueError):
        actions.solve(table, 8, 4, 1)
