"""Official-tolerance polishing with adaptive per-pair penetration allowances.

The official judge accepts a pair when the intersection area of the two
4096-vertex inscribed polygons is at most 1e-6.  Starting from a strictly
feasible state, this module alternates two steps:

1. polish the state with the augmented Lagrangian using one clearance margin
   per pair (a negative margin allows that pair to penetrate);
2. measure the official polygon intersection area of every near-contact pair
   and rescale that pair's allowance so the area approaches the target.  The
   area of an overlap grows like a power of the penetration depth; the
   exponent differs between arc contacts (3/2) and corner contacts (2), so it
   is estimated per pair from two consecutive rounds.

With `verify=True` the six-decimal rounding is applied after every round and
the frozen official judge is run; the valid state with the smallest radius is
kept.  A candidate produced here has positive-area overlaps by construction,
which is reported as its strict geometric status.
"""

from __future__ import annotations

import math
from collections.abc import Callable
from typing import NamedTuple

import numpy as np

from .geometry import PairTable, min_enclosing_circle, pair_clearance
from .io import round_placements, to_placements
from .model import unpack
from .relax import al_polish, recenter

AREA_TOL = 1e-6  # official overlap tolerance
DEFAULT_TARGET = 0.96e-6  # target area, leaving room for six-decimal rounding


class ToleranceResult(NamedTuple):
    """Outcome of a tolerance polish."""

    placements: list[dict[str, float]] | None  # best officially valid six-decimal placements
    score: float  # its official score, inf when none was verified
    areas: np.ndarray  # official pair areas of that state
    state: np.ndarray  # last polished state, container centre at the origin
    radius: float  # exact radius of the last polished state


def official_pair_areas(
    P: np.ndarray, TH: np.ndarray, pairs: PairTable, reach: float = 2.02
) -> np.ndarray:
    """Intersection area of the official polygons for every pair within reach."""
    from semicircle_packing.geometry import Semicircle, semicircle_polygon

    polys = [
        semicircle_polygon(Semicircle(float(P[i, 0]), float(P[i, 1]), float(TH[i]))) for i in range(len(P))
    ]
    areas = np.zeros(pairs.count)
    for k in range(pairs.count):
        i, j = int(pairs.i[k]), int(pairs.j[k])
        if math.hypot(P[i, 0] - P[j, 0], P[i, 1] - P[j, 1]) > reach:
            continue
        areas[k] = polys[i].intersection(polys[j]).area
    return areas


def official_score(placements: list[dict[str, float]]):
    """Run the frozen judge on already rounded placements."""
    from semicircle_packing.geometry import Semicircle
    from semicircle_packing.scoring import validate_and_score

    return validate_and_score(
        [Semicircle(x=p["x"], y=p["y"], theta=p["theta"]) for p in round_placements(placements)]
    )


def tolerance_polish(
    x: np.ndarray,
    pairs: PairTable,
    target: float = DEFAULT_TARGET,
    rounds: int = 24,
    mu: float = 1e5,
    outer: int = 20,
    maxiter: int = 300,
    seed_allowance: float = 2e-5,
    verify: bool = True,
    log: Callable[[str], None] | None = None,
    margins: np.ndarray | None = None,
    rounding_aware: bool = False,
    area_budget: float | None = None,
    *,
    on_incumbent: Callable[[list[dict[str, float]]], None] | None = None,
) -> ToleranceResult:
    """Polish a state under the official area tolerance.

    `margins` sets the initial per-pair clearance margins.  The default starts
    from strict feasibility; passing the penetration depths of an existing
    tolerance-exploiting state continues that state instead of resetting it.

    With `rounding_aware` the per-pair area target adapts to the areas of the
    *rounded* state: a pair whose rounded area approaches the tolerance gets a
    lower target, a pair with slack a higher one.  Six-decimal rounding changes
    the area of a flat-edge contact by more than the tolerance itself, so a
    uniform target has to leave slack that a per-pair target does not.

    `area_budget` restricts which verified states are kept: only a state whose
    *rounded* largest official area is within the budget becomes the incumbent.
    The server's area computation differs from the pinned local one by a few
    1e-9, so a candidate that sits exactly at the local limit can be rejected.

    `on_incumbent` receives each improving rounded placement verified within
    the area budget. Callers with a wall deadline can persist it immediately.
    """
    if margins is None:
        margins = np.full(pairs.count, 5e-6)
    pair_target = np.full(pairs.count, float(target))
    xp = x
    best: list[dict[str, float]] | None = None
    best_score = math.inf
    best_areas = np.zeros(pairs.count)
    prev_depth = np.zeros(pairs.count)
    prev_area = np.zeros(pairs.count)
    radius = math.inf
    areas = np.zeros(pairs.count)
    for round_index in range(rounds):
        xp, _ = al_polish(xp, pairs, margins, mu=mu, outer=outer, maxiter=maxiter, tol=1e-9, backend="c")
        xp = recenter(xp)
        P, TH, _ = unpack(xp)
        areas = official_pair_areas(P, TH, pairs)
        sd = pair_clearance(P, TH, pairs)
        depth = np.maximum(0.0, -sd)
        radius = float(min_enclosing_circle(P, TH)[2])
        if verify:
            placements = round_placements(to_placements(xp))
            result = official_score(placements)
            valid = bool(result.valid) and result.score is not None
            rounded_areas = None
            if rounding_aware or area_budget is not None:
                Pr = np.array([[p["x"], p["y"]] for p in placements], dtype=float)
                THr = np.array([p["theta"] for p in placements], dtype=float)
                rounded_areas = official_pair_areas(Pr, THr, pairs)
            within_budget = area_budget is None or float(rounded_areas.max()) <= area_budget
            if valid and within_budget and float(result.score) < best_score:  # type: ignore[arg-type]
                best, best_score, best_areas = placements, float(result.score), areas.copy()  # type: ignore[arg-type]
                if on_incumbent is not None:
                    on_incumbent(placements)
            if rounding_aware and rounded_areas is not None:
                pair_target = np.where(rounded_areas > 0.985 * AREA_TOL, pair_target * 0.95, pair_target)
                pair_target = np.where(
                    rounded_areas < 0.90 * AREA_TOL, np.minimum(pair_target * 1.02, float(target)), pair_target
                )
            if log is not None:
                verdict = f"valid {result.score:.9f}" if valid else "invalid"
                found = f"{best_score:.9f}" if best is not None else "none"
                log(
                    f"tolerance round {round_index:2d}  radius {radius:.9f}  rounded {verdict}"
                    f"  overlapping {int((areas > 1e-12).sum())}  max area {areas.max():.3e}  best {found}"
                )

        # Per-pair exponent of area against depth, estimated from two rounds.
        exponent = np.full(pairs.count, 2.0 / 3.0)
        both = (prev_area > 1e-12) & (areas > 1e-12) & (prev_depth > 0.0) & (depth > 0.0)
        log_depth = np.log(np.where(both, depth, 2.0) / np.where(both, prev_depth, 1.0))
        usable = both & (np.abs(log_depth) > 1e-3)
        ratio = np.log(np.where(usable, areas, 1.0) / np.where(usable, prev_area, 1.0)) / np.where(usable, log_depth, 1.0)
        exponent[usable] = np.clip(ratio[usable], 0.5, 2.0)

        overlapping = areas > 1e-12
        touching = sd < 2e-6
        scale = np.clip((pair_target / np.where(overlapping, areas, pair_target)) ** (1.0 / exponent), 0.7, 1.4)
        new_depth = np.where(overlapping, depth * scale, 0.0)
        new_depth[touching & ~overlapping] = seed_allowance
        prev_area, prev_depth = areas, depth
        margins = -new_depth
    return ToleranceResult(best, best_score, best_areas if best is not None else areas, xp, radius)
