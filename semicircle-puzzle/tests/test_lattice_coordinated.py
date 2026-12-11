"""Regression for evaluating two moved shapes in the same area cache trial."""

from pathlib import Path

import numpy as np

from semipack.geometry import PairTable
from semipack.io import read_candidate
from semipack.lattice import OfficialAreaCache, to_grid
from semipack.model import N_SHAPES


def test_pair_trial_matches_full_rebuild_and_supports_next_move() -> None:
    root = Path(__file__).resolve().parents[1]
    source = root / "experiments/runs/r3_anneal_ours/candidate.json"
    grid = to_grid(read_candidate(source))
    pairs = PairTable.upper(N_SHAPES)
    cache = OfficialAreaCache(grid, pairs)
    contact = int(np.argmax(cache.areas))
    i, j = int(pairs.i[contact]), int(pairs.j[contact])

    trial = grid.copy()
    trial[[i, j]] += [1, -2, 0]
    trial_areas = cache.trial_pair(trial, (i, j))
    assert np.any(trial_areas != cache.areas)
    np.testing.assert_array_equal(trial_areas, OfficialAreaCache(trial, pairs).areas)

    cache.accept(trial[i], i, trial_areas)
    cache.accept(trial[j], j, trial_areas)
    followup = trial.copy()
    followup[i] += [-1, 2, 1]
    next_areas = cache.trial(trial, i, followup[i])
    np.testing.assert_allclose(next_areas, OfficialAreaCache(followup, pairs).areas, atol=1e-17, rtol=0)
