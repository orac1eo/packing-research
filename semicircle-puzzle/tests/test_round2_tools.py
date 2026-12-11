"""Round-2 tooling: pool collection, tolerance target and the official area cache."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from semipack.geometry import PairTable, pair_clearance
from semipack.io import read_candidate, state_from_placements
from semipack.lattice import (
    OfficialAreaCache,
    anneal_official,
    from_grid,
    refine_official,
    repair_official,
    to_grid,
)
from semipack.model import N_SHAPES, unpack
from semipack.official_search import ToleranceHopConfig
from semipack.search import SearchConfig, run_search
from semipack.tolerance import official_pair_areas, tolerance_polish

ROOT = Path(__file__).resolve().parents[1]


def _arrays(placements: list[dict[str, float]]) -> tuple[np.ndarray, np.ndarray]:
    P = np.array([[p["x"], p["y"]] for p in placements], dtype=np.float64)
    TH = np.array([p["theta"] for p in placements], dtype=np.float64)
    return P, TH


def test_pool_collects_distinct_relaxed_minima(tmp_path: Path) -> None:
    """A short run writes a deduplicated, radius-sorted pool of relaxed states."""
    cfg = SearchConfig(
        seed=5,
        budget_s=2.0,
        move_weights=(1.0, 0.0, 0.0, 0.0),
        pool_threshold=3.5,
        pool_max=20,
    )
    summary = run_search(cfg, tmp_path, log=lambda line: None)
    index = json.loads((tmp_path / "pool" / "index.json").read_text(encoding="utf-8"))
    assert summary["pool_size"] == len(index)
    assert 1 <= len(index) <= 20
    radii = [entry["proxy_radius"] for entry in index]
    assert radii == sorted(radii)
    state = json.loads((tmp_path / "pool" / index[0]["file"]).read_text(encoding="utf-8"))
    assert len(state) == 3 * N_SHAPES + 1
    assert all(np.isfinite(state))


def test_official_area_cache_matches_a_full_evaluation() -> None:
    """The incremental cache must agree with a full official polygon evaluation."""
    placements = read_candidate(ROOT / "solutions" / "round1_official.json")
    pairs = PairTable.upper(N_SHAPES)
    grid = to_grid(placements)
    cache = OfficialAreaCache(grid, pairs)
    P, TH = _arrays(from_grid(grid))
    assert np.allclose(cache.areas, official_pair_areas(P, TH, pairs), atol=1e-18, rtol=0.0)

    row = grid[3] + np.array([1, 0, 1], dtype=np.int64)
    trial = cache.trial(grid, 3, row)
    moved = grid.copy()
    moved[3] = row
    P2, TH2 = _arrays(from_grid(moved))
    assert np.allclose(trial, official_pair_areas(P2, TH2, pairs), atol=1e-18, rtol=0.0)


def test_refine_official_keeps_the_state_within_tolerance() -> None:
    """The hard-constraint refinement must never leave the official feasible set."""
    placements = read_candidate(ROOT / "solutions" / "round1_official.json")
    refined, info = refine_official(placements, max_sweeps=3, seed=0)
    P, TH = _arrays(refined)
    assert float(official_pair_areas(P, TH, PairTable.upper(N_SHAPES)).max()) <= 1e-6
    assert float(info["radius"]) <= float(info["start_radius"]) + 1e-12


def test_grid_repair_projects_an_invalid_state_into_tolerance() -> None:
    """Pushing one shape into a neighbour breaks the tolerance; the repair must restore it."""
    placements = read_candidate(ROOT / "solutions" / "round1_official.json")
    pairs = PairTable.upper(N_SHAPES)
    P, TH, _ = unpack(state_from_placements(placements))
    sd, ux, uy, _, _ = pair_clearance(P, TH, pairs, grad=True)
    k = int(np.argmin(sd))
    i = int(pairs.i[k])
    grid = to_grid(placements)
    grid[i, 0] += round(40 * ux[k])
    grid[i, 1] += round(40 * uy[k])
    broken = from_grid(grid)
    Q, T = _arrays(broken)
    assert float(official_pair_areas(Q, T, pairs).max()) > 1e-6
    repaired, info = repair_official(broken, max_sweeps=20, seed=0)
    Q2, T2 = _arrays(repaired)
    assert float(official_pair_areas(Q2, T2, pairs).max()) <= 1e-6
    assert float(info["max_official_area"]) <= 1e-6


def test_rounding_search_keeps_the_state_feasible() -> None:
    """A short annealing run must stay inside the area budget and never worsen the radius."""
    placements = read_candidate(ROOT / "solutions" / "round2_official.json")
    annealed, info = anneal_official(
        placements, max_seconds=3.0, seed=0, area_tol=0.996e-6, t_start=2e-7, t_end=1e-9
    )
    P, TH = _arrays(annealed)
    assert float(official_pair_areas(P, TH, PairTable.upper(N_SHAPES)).max()) <= 0.996e-6
    assert float(info["best_radius"]) <= float(info["start_radius"]) + 1e-12


def test_tolerance_hop_config_carries_the_target() -> None:
    cfg = ToleranceHopConfig(seed=1, budget_s=1.0, target=0.99e-6)
    assert cfg.target == 0.99e-6


def test_tolerance_polish_at_a_higher_target_stays_officially_valid() -> None:
    """The polish at a higher area target must still return an officially valid state."""
    x = state_from_placements(read_candidate(ROOT / "solutions" / "round1_strict.json"))
    pairs = PairTable.upper(N_SHAPES)
    res = tolerance_polish(x, pairs, target=0.99e-6, rounds=2, verify=True)
    assert res.placements is not None
    assert res.score < 2.948692737  # the tolerance lowers the strict radius


def test_tolerance_polish_continues_from_given_margins() -> None:
    """Passing the penetration depths of a candidate keeps the polish in the tolerance regime."""
    x = state_from_placements(read_candidate(ROOT / "solutions" / "round1_official.json"))
    pairs = PairTable.upper(N_SHAPES)
    P, TH, _ = unpack(x)
    sd = pair_clearance(P, TH, pairs)
    margins = np.where(sd < 0.0, sd, 5e-6)
    res = tolerance_polish(x, pairs, target=0.99e-6, rounds=2, verify=True, margins=margins)
    assert res.radius < 2.948692737
    if res.placements is not None:
        assert res.score < 2.948692737
