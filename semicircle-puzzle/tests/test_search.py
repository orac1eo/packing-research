"""Checks of the search moves and of the checkpoint path."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from semipack import fast
from semipack.geometry import PairTable, pair_clearance
from semipack.io import read_candidate, state_from_placements
from semipack.model import N_SHAPES, unpack
from semipack.official import score_file
from semipack.search import SearchConfig, SearchState, apply_move, checkpoint, random_state

ROOT = Path(__file__).resolve().parents[1]
needs_kernel = pytest.mark.skipif(fast.load_kernel() is None, reason="compiled kernel unavailable")


def test_random_state_is_reproducible() -> None:
    a = random_state(np.random.default_rng(5))
    b = random_state(np.random.default_rng(5))
    assert np.array_equal(a, b)
    assert a.shape == (3 * N_SHAPES + 1,)


@needs_kernel
def test_every_move_keeps_a_valid_state() -> None:
    cfg = SearchConfig(seed=3, budget_s=1.0)
    rng = np.random.default_rng(3)
    x = random_state(rng)
    seen = set()
    for _ in range(40):
        trial, name = apply_move(rng, x, cfg)
        seen.add(name)
        P, TH, R = unpack(trial)
        assert P.shape == (N_SHAPES, 2) and TH.shape == (N_SHAPES,) and np.isfinite(trial).all()
        assert R > 0.0
    assert seen == {"kick", "reinsert", "flip", "shift"}


@needs_kernel
def test_reinsert_finds_a_clear_placement() -> None:
    """After reinsertion the moved shape has the clearance the scan reported."""
    cfg = SearchConfig(seed=4, budget_s=1.0)
    rng = np.random.default_rng(4)
    P = np.array([[0.0, 0.0], [2.0, 0.0], [0.0, 2.0]] + [[6.0 + i, 6.0] for i in range(12)])
    TH = np.zeros(15)
    from semipack.search import move_reinsert

    Pn, THn, _ = move_reinsert(rng, P, TH, 3.0, cfg)
    moved = int(np.flatnonzero((np.abs(Pn - P).sum(axis=1) > 0) | (THn != TH))[0])
    pairs = PairTable.upper(15)
    sd = pair_clearance(Pn, THn, pairs)
    others = [k for k in range(pairs.count) if pairs.i[k] == moved or pairs.j[k] == moved]
    assert float(sd[others].min()) > 0.0


@needs_kernel
def test_checkpoint_writes_an_officially_valid_candidate(tmp_path: Path) -> None:
    """The pinned baseline, polished, is strictly feasible and officially valid."""
    cfg = SearchConfig(seed=1, budget_s=1.0, polish_outer=12, polish_maxiter=200)
    x = state_from_placements(read_candidate(ROOT / "vendor" / "official" / "solution.json"))
    state = SearchState()
    stored = checkpoint(x, PairTable.upper(N_SHAPES), cfg, state, tmp_path)
    assert stored
    candidate = tmp_path / "candidate.json"
    assert candidate.exists()
    result = score_file(candidate)
    assert result.valid and result.score is not None
    assert abs(result.score - 3.5) < 1e-3
    data = json.loads(candidate.read_text(encoding="utf-8"))
    assert len(data) == 15
    for item in data:
        assert all(round(item[k], 6) == item[k] for k in ("x", "y", "theta"))
    score = json.loads((tmp_path / "score.json").read_text(encoding="utf-8"))
    assert score["candidate_sha256"] == state.best_sha256
