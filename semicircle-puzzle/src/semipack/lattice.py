"""Refinement on the six-decimal lattice.

The competition scores the six-decimal JSON, so the last step of the search is
a discrete local search on that grid.  Both variants use greedy
first-improvement coordinate descent with single-unit moves on x, y and theta
of one shape and the four diagonal moves of one shape.

* :func:`refine_strict` minimises the exact enclosing radius subject to a
  non-negative clearance for every pair (true non-overlap).
* :func:`refine_official` minimises it subject to every official polygon
  intersection area being at most 1e-6.
"""

from __future__ import annotations

import numpy as np

from . import fast
from .geometry import PairTable, min_enclosing_circle, pair_clearance
from .io import round_placements
from .model import N_SHAPES
from .tolerance import AREA_TOL, official_pair_areas

UNIT = 1e-6
MOVES: tuple[tuple[int, int, int], ...] = (
    (1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1),
    (1, 1, 0), (1, -1, 0), (-1, 1, 0), (-1, -1, 0),
)


def to_grid(placements: list[dict[str, float]]) -> np.ndarray:
    """Rounded placements to integer grid coordinates, shape (N, 3)."""
    rounded = round_placements(placements)
    return np.array(
        [[round(p["x"] / UNIT), round(p["y"] / UNIT), round(p["theta"] / UNIT)] for p in rounded],
        dtype=np.int64,
    )


def from_grid(grid: np.ndarray) -> list[dict[str, float]]:
    """Integer grid coordinates to rounded placements."""
    return [
        {"x": round(int(g[0]) * UNIT, 6), "y": round(int(g[1]) * UNIT, 6), "theta": round(int(g[2]) * UNIT, 6)}
        for g in grid
    ]


def _clearance(P: np.ndarray, TH: np.ndarray, pairs: PairTable) -> float:
    if fast.load_kernel() is not None:
        return float(fast.pair_clearance_c(P, TH)[0].min())
    return float(pair_clearance(P, TH, pairs).min())


def refine_strict(
    placements: list[dict[str, float]],
    max_sweeps: int = 80,
    seed: int = 0,
    pairs: PairTable | None = None,
) -> tuple[list[dict[str, float]], dict[str, object]]:
    """Lattice descent keeping every pair clearance non-negative."""
    pairs = pairs or PairTable.upper(N_SHAPES)
    rng = np.random.default_rng(seed)
    grid = to_grid(placements)
    n = len(grid)

    def measure(g: np.ndarray) -> tuple[float, float]:
        P = g[:, :2].astype(np.float64) * UNIT
        TH = g[:, 2].astype(np.float64) * UNIT
        return float(min_enclosing_circle(P, TH)[2]), _clearance(P, TH, pairs)

    radius, clearance = measure(grid)
    start = radius
    sweeps = 0
    improved = True
    while improved and sweeps < max_sweeps:
        improved = False
        sweeps += 1
        for i in rng.permutation(n):
            for move in MOVES:
                trial = grid.copy()
                trial[i] += move
                r, c = measure(trial)
                if c >= 0.0 and r < radius - 1e-12:
                    grid, radius, clearance = trial, r, c
                    improved = True
    return from_grid(grid), {
        "start_radius": start,
        "radius": radius,
        "min_clearance": clearance,
        "sweeps": sweeps,
    }


def refine_official(
    placements: list[dict[str, float]],
    max_sweeps: int = 12,
    seed: int = 0,
    pairs: PairTable | None = None,
    area_tol: float = AREA_TOL,
) -> tuple[list[dict[str, float]], dict[str, object]]:
    """Lattice descent keeping every official intersection area within tolerance.

    Only the pairs that involve the moved shape can change, so each trial
    re-measures fourteen official polygon intersections.
    """
    pairs = pairs or PairTable.upper(N_SHAPES)
    rng = np.random.default_rng(seed)
    grid = to_grid(placements)
    n = len(grid)
    touching = np.array(
        [
            (pairs.i == a) | (pairs.j == a)
            for a in range(n)
        ]
    )

    def measure(g: np.ndarray) -> tuple[float, float]:
        P = g[:, :2].astype(np.float64) * UNIT
        TH = g[:, 2].astype(np.float64) * UNIT
        return float(min_enclosing_circle(P, TH)[2]), float(official_pair_areas(P, TH, pairs).max())

    radius, area = measure(grid)
    start = radius
    sweeps = 0
    improved = True
    while improved and sweeps < max_sweeps:
        improved = False
        sweeps += 1
        for i in rng.permutation(n):
            for move in MOVES:
                trial = grid.copy()
                trial[i] += move
                P = trial[:, :2].astype(np.float64) * UNIT
                TH = trial[:, 2].astype(np.float64) * UNIT
                r = float(min_enclosing_circle(P, TH)[2])
                if r >= radius - 1e-12:
                    continue
                sub = PairTable(pairs.i[touching[i]], pairs.j[touching[i]])
                worst = float(official_pair_areas(P, TH, sub).max())
                if worst <= area_tol:
                    grid, radius, area = trial, r, worst
                    improved = True
    return from_grid(grid), {
        "start_radius": start,
        "radius": radius,
        "max_official_area": area,
        "sweeps": sweeps,
    }
