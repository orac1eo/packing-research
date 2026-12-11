"""Refinement on the six-decimal lattice.

The competition scores the six-decimal JSON, so the last step of the search is
a discrete local search on that grid.  All variants use greedy
first-improvement coordinate descent with single-unit moves on x, y and theta
of one shape and the four diagonal moves of one shape.

* :func:`refine_strict` minimises the exact enclosing radius subject to a
  non-negative clearance for every pair (true non-overlap).
* :func:`refine_official` minimises it subject to every official polygon
  intersection area being at most 1e-6; with `penalty > 0` the constraint
  becomes a soft term, which lets the descent walk through invalid states.
* :func:`repair_official` almost ignores the radius and only reduces the total
  official area above the tolerance.  It is a best-effort projection: in a
  jammed packing a single-shape move cannot always lower one contact without
  raising another, so it can stall slightly above the tolerance.

The official areas are evaluated through :class:`OfficialAreaCache`, which
rebuilds only the polygon of the moved shape, re-intersects the pairs that
involve it and skips pairs whose centres are too far apart to intersect.  The
cache uses the same coordinate conversion as :func:`from_grid`, so its areas
are bit-identical to a full evaluation.
"""

from __future__ import annotations

import math
import time
from collections.abc import Callable

import numpy as np

from . import fast
from .geometry import PairTable, min_enclosing_circle, pair_clearance
from .io import round_placements
from .model import N_SHAPES
from .tolerance import AREA_TOL

UNIT = 1e-6
REACH = 2.02  # two unit semicircles whose centres are farther apart cannot intersect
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


def _placement(row: np.ndarray) -> tuple[float, float, float]:
    """Grid row to the exact floats that :func:`from_grid` writes."""
    return round(int(row[0]) * UNIT, 6), round(int(row[1]) * UNIT, 6), round(int(row[2]) * UNIT, 6)


def _polygon(row: np.ndarray):
    """Official 4096-vertex polygon of one grid row."""
    from semicircle_packing.geometry import Semicircle, semicircle_polygon

    x, y, theta = _placement(row)
    return semicircle_polygon(Semicircle(x, y, theta))


def _centres(grid: np.ndarray) -> np.ndarray:
    return np.array([_placement(row)[:2] for row in grid], dtype=np.float64)


def _angles(grid: np.ndarray) -> np.ndarray:
    return np.array([_placement(row)[2] for row in grid], dtype=np.float64)


def _radius_of(grid: np.ndarray) -> float:
    return float(min_enclosing_circle(_centres(grid), _angles(grid))[2])


def _excess(areas: np.ndarray, area_tol: float) -> float:
    """Total official area above the tolerance."""
    return float(np.maximum(0.0, areas - area_tol).sum())


class OfficialAreaCache:
    """Official polygon intersection areas of a grid state, updated at moved shapes."""

    def __init__(self, grid: np.ndarray, pairs: PairTable) -> None:
        self.pairs = pairs
        self.polys = [_polygon(row) for row in grid]
        self.areas = np.zeros(pairs.count)
        P = _centres(grid)
        for k in range(pairs.count):
            i, j = int(pairs.i[k]), int(pairs.j[k])
            if float(np.hypot(*(P[i] - P[j]))) > REACH:
                continue
            self.areas[k] = self.polys[i].intersection(self.polys[j]).area

    def trial(self, grid: np.ndarray, i: int, row: np.ndarray) -> np.ndarray:
        """Areas of every pair if shape `i` were placed at grid row `row`."""
        poly = _polygon(row)
        areas = self.areas.copy()
        P = _centres(grid)
        here = np.array(_placement(row)[:2], dtype=np.float64)
        for k in np.flatnonzero((self.pairs.i == i) | (self.pairs.j == i)):
            other = int(self.pairs.j[k]) if int(self.pairs.i[k]) == i else int(self.pairs.i[k])
            if float(np.hypot(*(here - P[other]))) > REACH:
                areas[k] = 0.0
                continue
            areas[k] = poly.intersection(self.polys[other]).area
        return areas

    def accept(self, row: np.ndarray, i: int, areas: np.ndarray) -> None:
        """Store the state after shape `i` has been moved to grid row `row`."""
        self.polys[i] = _polygon(row)
        self.areas = areas

    def trial_pair(self, grid: np.ndarray, moved: tuple[int, int]) -> np.ndarray:
        """Areas in a trial grid where both shapes in `moved` have been displaced."""
        new_polys = {i: _polygon(grid[i]) for i in moved}
        areas = self.areas.copy()
        centres = _centres(grid)
        for k, (i, j) in enumerate(zip(self.pairs.i, self.pairs.j, strict=True)):
            if i not in new_polys and j not in new_polys:
                continue
            if float(np.hypot(*(centres[i] - centres[j]))) > REACH:
                areas[k] = 0.0
                continue
            pi = new_polys.get(i, self.polys[i])
            pj = new_polys.get(j, self.polys[j])
            areas[k] = pi.intersection(pj).area
        return areas


def _descend(grid: np.ndarray, cache: OfficialAreaCache, objective, max_sweeps: int, seed: int):
    """Greedy first-improvement descent of `objective(grid, areas)`."""
    rng = np.random.default_rng(seed)
    best = objective(grid, cache.areas)
    sweeps = 0
    improved = True
    while improved and sweeps < max_sweeps:
        improved = False
        sweeps += 1
        for i in rng.permutation(len(grid)):
            for move in MOVES:
                row = grid[i] + move
                areas = cache.trial(grid, i, row)
                trial = grid.copy()
                trial[i] = row
                value = objective(trial, areas)
                if value < best - 1e-18:
                    grid, best = trial, value
                    cache.accept(row, i, areas)
                    improved = True
    return grid, cache, sweeps


def anneal_official(
    placements: list[dict[str, float]],
    max_seconds: float = 120.0,
    seed: int = 0,
    area_tol: float = AREA_TOL,
    penalty: float = 1e2,
    t_start: float = 2e-6,
    t_end: float = 2e-8,
    steps: tuple[int, ...] = (1, 2),
    pairs: PairTable | None = None,
    *,
    coordinated: bool = False,
    on_incumbent: Callable[[list[dict[str, float]]], None] | None = None,
) -> tuple[list[dict[str, float]], dict[str, object]]:
    """Simulated annealing on the six-decimal grid under the official area constraint.

    The objective is the radius plus `penalty` times the total official area above
    `area_tol`.  Unlike :func:`refine_official` the search accepts uphill moves, so it
    can walk through invalid states and leave the point where the greedy descent stalls.
    The best state whose areas are all within `area_tol` is returned; when no such state
    is found the starting state is returned unchanged.

    With `coordinated`, half the proposals translate two shapes in a contact of the
    starting state by the same grid offset, preserving their relative placement.
    """
    pairs = pairs or PairTable.upper(N_SHAPES)
    rng = np.random.default_rng(seed)
    grid = to_grid(placements)
    n = len(grid)
    cache = OfficialAreaCache(grid, pairs)
    contact_pairs = [
        (int(pairs.i[k]), int(pairs.j[k])) for k in np.flatnonzero(cache.areas > 0.0)
    ] if coordinated else []
    translations = tuple(move for move in MOVES if move[2] == 0)
    start_radius = _radius_of(grid)
    start_excess = _excess(cache.areas, area_tol)

    def evaluate(g: np.ndarray, areas: np.ndarray) -> tuple[float, float, float]:
        radius = _radius_of(g)
        excess = _excess(areas, area_tol)
        return radius + penalty * excess, radius, excess

    cur_f, cur_r, cur_x = evaluate(grid, cache.areas)
    best_grid = grid.copy() if cur_x <= 0.0 else None
    best_radius = cur_r if cur_x <= 0.0 else math.inf
    trials = 0
    accepted = 0
    coordinated_trials = 0
    coordinated_accepted = 0
    began = time.perf_counter()
    if best_grid is not None and on_incumbent is not None:
        on_incumbent(from_grid(best_grid))
    while True:
        elapsed = time.perf_counter() - began
        if elapsed >= max_seconds:
            break
        temperature = t_start * (t_end / t_start) ** (elapsed / max_seconds)
        trial = grid.copy()
        use_pair = bool(contact_pairs) and rng.random() < 0.5
        if use_pair:
            i, j = contact_pairs[int(rng.integers(len(contact_pairs)))]
            move = np.array(translations[int(rng.integers(len(translations)))], dtype=np.int64)
            trial[[i, j]] += int(rng.choice(steps)) * move
            areas = cache.trial_pair(trial, (i, j))
            coordinated_trials += 1
        else:
            i = int(rng.integers(n))
            step = int(rng.choice(steps))
            move = np.array(MOVES[int(rng.integers(len(MOVES)))], dtype=np.int64)
            trial[i] += step * move
            areas = cache.trial(grid, i, trial[i])
        f, r, x = evaluate(trial, areas)
        trials += 1
        if f <= cur_f or rng.random() < math.exp(-(f - cur_f) / max(temperature, 1e-30)):
            grid = trial
            cache.accept(trial[i], i, areas)
            if use_pair:
                cache.accept(trial[j], j, areas)
                coordinated_accepted += 1
            cur_f, cur_r, cur_x = f, r, x
            accepted += 1
            if x <= 0.0 and r < best_radius:
                best_grid, best_radius = trial.copy(), r
                if on_incumbent is not None:
                    on_incumbent(from_grid(best_grid))
    out = from_grid(best_grid if best_grid is not None else to_grid(placements))
    report = {
        "start_radius": start_radius,
        "start_excess": start_excess,
        "best_radius": best_radius if best_grid is not None else None,
        "final_radius": cur_r,
        "final_excess": cur_x,
        "trials": trials,
        "accepted": accepted,
        "seconds": time.perf_counter() - began,
    }
    if coordinated:
        report.update(
            contact_pairs=len(contact_pairs),
            coordinated_trials=coordinated_trials,
            coordinated_accepted=coordinated_accepted,
        )
    return out, report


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


def repair_official(
    placements: list[dict[str, float]],
    max_sweeps: int = 40,
    seed: int = 0,
    pairs: PairTable | None = None,
    area_tol: float = AREA_TOL,
) -> tuple[list[dict[str, float]], dict[str, object]]:
    """Best-effort reduction of the total official area above the tolerance.

    The radius only breaks ties.  This is the projection step for a continuous
    tolerance-polished state whose six-decimal rounding pushed a pair over the
    tolerance; it can stall in a jammed packing, so callers must check the
    returned maximum area.
    """
    pairs = pairs or PairTable.upper(N_SHAPES)
    grid = to_grid(placements)
    cache = OfficialAreaCache(grid, pairs)
    start = float(cache.areas.max())
    grid, cache, sweeps = _descend(
        grid, cache, lambda g, a: _excess(a, area_tol) + 1e-9 * _radius_of(g), max_sweeps, seed
    )
    return from_grid(grid), {
        "start_max_area": start,
        "max_official_area": float(cache.areas.max()),
        "sweeps": sweeps,
    }


def refine_official(
    placements: list[dict[str, float]],
    max_sweeps: int = 12,
    seed: int = 0,
    pairs: PairTable | None = None,
    area_tol: float = AREA_TOL,
    penalty: float = 0.0,
) -> tuple[list[dict[str, float]], dict[str, object]]:
    """Lattice descent keeping every official intersection area within tolerance.

    With `penalty = 0` the tolerance is a hard constraint, as in round 1.  With a
    positive penalty the area above the tolerance is priced into the objective,
    so the descent can start from an invalid state and walk into the feasible set.
    """
    pairs = pairs or PairTable.upper(N_SHAPES)
    grid = to_grid(placements)
    cache = OfficialAreaCache(grid, pairs)
    start = _radius_of(grid)

    def objective(g: np.ndarray, areas: np.ndarray) -> float:
        if penalty <= 0.0 and float(areas.max()) > area_tol:
            return math.inf
        return _radius_of(g) + penalty * _excess(areas, area_tol)

    grid, cache, sweeps = _descend(grid, cache, objective, max_sweeps, seed)
    return from_grid(grid), {
        "start_radius": start,
        "radius": _radius_of(grid),
        "max_official_area": float(cache.areas.max()),
        "sweeps": sweeps,
    }
