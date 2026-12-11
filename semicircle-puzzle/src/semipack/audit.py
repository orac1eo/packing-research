"""Independent geometric audit of a candidate file.

The audit is deliberately separate from the official judge.  It reports

* the official validity and score (through the frozen adapter);
* the exact signed clearance of every pair from the analytic kernel, whose
  sign convention is: >= 0 means the closed semicircles have disjoint interiors;
* polygon intersection areas bracketing the true area of any overlapping pair
  (inscribed polygons give a lower bound, circumscribed polygons an upper bound);
* the exact containment margin of every shape with respect to the enclosing
  circle;
* the contact graph classified into arc-arc, arc-flat and flat-flat contacts;
* sensitivity of the radius and of the smallest clearance to a one-unit change
  of the six-decimal grid.
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
from shapely.geometry import Polygon

from .geometry import PairTable, contact_features, containment, min_enclosing_circle, pair_clearance
from .io import read_candidate
from .official import score_file

CONTACT_TOL = 1e-6


def _polygon(p: np.ndarray, th: float, n_arc: int, circumscribed: bool) -> Polygon:
    ang = np.linspace(th - math.pi / 2, th + math.pi / 2, n_arc)
    radius = 1.0 / math.cos(math.pi / (2 * (n_arc - 1))) if circumscribed else 1.0
    return Polygon(np.column_stack([p[0] + radius * np.cos(ang), p[1] + radius * np.sin(ang)]))


def audit_file(
    path: str | Path, dense_points: int = 65536, contact_tol: float | None = None
) -> dict[str, object]:
    """Audit a six-decimal candidate file and return a JSON-ready report.

    `contact_tol` is the clearance below which a pair counts as a contact.
    By default an overlapping candidate uses 1e-6 and a strictly feasible one
    1e-4, because strictly feasible candidates are polished with a positive
    clearance margin of a few 1e-6.
    """
    placements = read_candidate(path)
    P = np.array([[round(float(p["x"]), 6), round(float(p["y"]), 6)] for p in placements])
    TH = np.array([round(float(p["theta"]), 6) for p in placements])
    n = len(P)
    pairs = PairTable.upper(n)

    official = score_file(path)
    cx, cy, radius = min_enclosing_circle(P, TH)
    sd = pair_clearance(P, TH, pairs)
    rho = containment(P, TH, np.array([cx, cy]))

    order = np.argsort(sd)
    overlapping: list[dict[str, object]] = []
    for k in order:
        if float(sd[k]) > 1e-4:
            break
        i, j = int(pairs.i[k]), int(pairs.j[k])
        rec: dict[str, object] = {"i": i, "j": j, "clearance": float(sd[k])}
        if float(sd[k]) < 0.0:
            ins = _polygon(P[i], TH[i], dense_points, False).intersection(
                _polygon(P[j], TH[j], dense_points, False)
            )
            out = _polygon(P[i], TH[i], dense_points, True).intersection(
                _polygon(P[j], TH[j], dense_points, True)
            )
            rec["area_inscribed"] = float(ins.area)
            rec["area_circumscribed"] = float(out.area)
            rec["area_official_polygon"] = float(
                _polygon(P[i], TH[i], 4096, False).intersection(_polygon(P[j], TH[j], 4096, False)).area
            )
        overlapping.append(rec)

    if contact_tol is None:
        contact_tol = CONTACT_TOL if float(sd.min()) < 0.0 else 1e-4
    contacts = contact_features(P, TH, pairs, tol=contact_tol)
    kinds = {"arc-arc": 0, "arc-flat": 0, "flat-arc": 0, "flat-flat": 0}
    degree = np.zeros(n, dtype=int)
    for c in contacts:
        kinds[f"{c['feature_i']}-{c['feature_j']}"] += 1
        degree[int(c["i"])] += 1
        degree[int(c["j"])] += 1

    # Sensitivity to one grid unit (1e-6) in each coordinate.
    step = 1e-6
    radius_shift = 0.0
    clearance_shift = 0.0
    for i in range(n):
        for axis in (0, 1):
            for delta in (-step, step):
                Q = P.copy()
                Q[i, axis] += delta
                radius_shift = max(radius_shift, abs(min_enclosing_circle(Q, TH)[2] - radius))
                clearance_shift = max(clearance_shift, abs(float(pair_clearance(Q, TH, pairs).min()) - float(sd.min())))
        for delta in (-step, step):
            T = TH.copy()
            T[i] += delta
            radius_shift = max(radius_shift, abs(min_enclosing_circle(P, T)[2] - radius))
            clearance_shift = max(clearance_shift, abs(float(pair_clearance(P, T, pairs).min()) - float(sd.min())))

    worst = overlapping[0] if overlapping else None
    strict = bool(float(sd.min()) >= 0.0)
    return {
        "file": str(path),
        "n": n,
        "official": {
            "valid": bool(official.valid),
            "score": official.score,
            "mec": list(official.mec) if official.mec else None,
            "errors": list(official.errors),
        },
        "exact": {
            "mec_center": [cx, cy],
            "mec_radius": radius,
            "min_pair_clearance": float(sd.min()),
            "strict_nonoverlap": strict,
            "max_overlap_area_lower_bound": max(
                (float(r["area_inscribed"]) for r in overlapping if "area_inscribed" in r), default=0.0
            ),
            "max_overlap_area_upper_bound": max(
                (float(r["area_circumscribed"]) for r in overlapping if "area_circumscribed" in r), default=0.0
            ),
            "containment_margin_min": float(radius - rho.max()),
        },
        "pairs_below_1e-4": overlapping,
        "worst_pair": worst,
        "contacts": {
            "tolerance": contact_tol,
            "count": len(contacts),
            "kinds": kinds,
            "degree": degree.tolist(),
            "flat_overlap_lengths": [
                float(c["flat_overlap"]) for c in contacts if c.get("flat_overlap", 0.0) > 0.0
            ],
        },
        "grid_sensitivity": {
            "step": step,
            "max_radius_change": radius_shift,
            "max_min_clearance_change": clearance_shift,
        },
        "strict_shape_status": "strict" if strict else "overlapping",
    }
