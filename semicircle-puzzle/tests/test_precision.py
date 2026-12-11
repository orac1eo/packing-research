"""Checks of the precision stage: tolerance areas and lattice refinement."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest

from semipack import fast
from semipack.geometry import PairTable
from semipack.io import read_candidate
from semipack.lattice import from_grid, refine_strict, to_grid
from semipack.model import N_SHAPES
from semipack.tolerance import AREA_TOL, official_pair_areas

ROOT = Path(__file__).resolve().parents[1]
needs_kernel = pytest.mark.skipif(fast.load_kernel() is None, reason="compiled kernel unavailable")


def _arrays(path: Path) -> tuple[np.ndarray, np.ndarray]:
    data = read_candidate(path)
    P = np.array([[round(float(d["x"]), 6), round(float(d["y"]), 6)] for d in data])
    TH = np.array([round(float(d["theta"]), 6) for d in data])
    return P, TH


def test_official_areas_reproduce_the_judge_verdict() -> None:
    """The area helper uses the judge's polygons, so its verdict must agree."""
    pairs = PairTable.upper(N_SHAPES)
    P, TH = _arrays(ROOT / "solutions" / "published_rorz.json")
    areas = official_pair_areas(P, TH, pairs)
    assert areas.max() < AREA_TOL
    assert areas.max() > 0.99e-6  # the witness saturates the tolerance
    # Pairs that involve a far-away shape have exactly zero area.
    P2 = P.copy()
    P2[1] += np.array([0.0, 50.0])
    areas2 = official_pair_areas(P2, TH, pairs)
    assert areas2[(pairs.i == 1) | (pairs.j == 1)].max() == 0.0


def test_grid_roundtrip_keeps_six_decimals() -> None:
    from semipack.io import round_placements

    raw = read_candidate(ROOT / "vendor" / "official" / "solution.json")
    data = round_placements(raw)  # the pinned baseline stores full-precision angles
    assert data[1]["theta"] == 3.141593
    grid = to_grid(raw)
    back = from_grid(grid)
    assert back == data
    for item in back:
        assert all(round(item[k], 6) == item[k] for k in ("x", "y", "theta"))


@needs_kernel
def test_strict_lattice_refinement_never_increases_the_radius() -> None:
    from semipack.geometry import min_enclosing_circle, pair_clearance
    from semipack.io import round_placements, state_from_placements, to_placements
    from semipack.official import score_file
    from semipack.relax import al_polish, recenter

    pairs = PairTable.upper(N_SHAPES)
    # The pinned baseline overlaps by 3.5e-7, so polish it to strict feasibility first.
    x = state_from_placements(read_candidate(ROOT / "vendor" / "official" / "solution.json"))
    xp, _ = al_polish(x, pairs, 5e-6, mu=1e4, outer=15, maxiter=200, backend="c")
    data = round_placements(to_placements(recenter(xp)))
    refined, info = refine_strict(data, max_sweeps=6, seed=1)
    assert info["radius"] <= info["start_radius"] + 1e-12
    P = np.array([[p["x"], p["y"]] for p in refined])
    TH = np.array([p["theta"] for p in refined])
    assert float(pair_clearance(P, TH, pairs).min()) >= 0.0
    assert abs(float(min_enclosing_circle(P, TH)[2]) - float(info["radius"])) < 1e-12
    out = ROOT / "experiments" / "tmp" / "lattice_test.json"
    from semipack.io import write_candidate

    write_candidate(out, refined)
    result = score_file(out)
    assert result.valid and result.score is not None
    assert abs(result.score - float(info["radius"])) < 1e-9
    assert all(math.isfinite(v) for p in refined for v in p.values())
