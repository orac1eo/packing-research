#!/usr/bin/env python
"""Rounding-robust ceiling of a basin (round 3, analysis).

Six-decimal rounding moves each coordinate by up to 5e-7, so the relative normal
displacement of a contact can grow by about 1.4e-6 in the worst case.  A
contact whose area tolerance is already used up at a penetration of 7e-5 (an arc
contact) loses about 2 % of that penetration to rounding, a corner contact with
7e-4 loses 0.2 %, and a parallel flat contact with 5e-7 loses all of it.  The
polish therefore exploits every contact up to its maximum penetration minus the
rounding shift, and the resulting state is rounded and judged.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from datetime import UTC, datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
from _ledger import SCORER_COMMIT, append_row, solver_digest

from semipack.geometry import PairTable, contact_features, min_enclosing_circle, pair_clearance
from semipack.io import (
    read_candidate,
    round_placements,
    sha256_file,
    state_from_placements,
    to_placements,
    write_candidate,
)
from semipack.lattice import refine_official, repair_official
from semipack.model import N_SHAPES, unpack
from semipack.relax import al_polish, recenter
from semipack.tolerance import official_pair_areas, official_score

MARGIN = 5e-6
CONTACT_TOL = 1e-4


def pair_area(Pi: np.ndarray, THi: float, Pj: np.ndarray, THj: float) -> float:
    """Official polygon intersection area of one pair."""
    from semicircle_packing.geometry import Semicircle, semicircle_polygon

    a = semicircle_polygon(Semicircle(float(Pi[0]), float(Pi[1]), float(THi)))
    b = semicircle_polygon(Semicircle(float(Pj[0]), float(Pj[1]), float(THj)))
    return float(a.intersection(b).area)


def max_penetration(P: np.ndarray, TH: np.ndarray, k: int, pairs: PairTable, target: float) -> float:
    """Relative normal displacement at which pair k reaches the target area."""
    i, j = int(pairs.i[k]), int(pairs.j[k])
    g = pair_clearance(P, TH, pairs, grad=True)
    u = np.array([float(g.ux[k]), float(g.uy[k])])

    def area(t: float) -> float:
        return pair_area(P[i] + 0.5 * t * u, TH[i], P[j] - 0.5 * t * u, TH[j])

    lo, hi = 0.0, 2e-3
    if area(hi) <= target:
        return hi
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if area(mid) < target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def polish(
    x: np.ndarray, pairs: PairTable, margins: np.ndarray, outer: int = 30, maxiter: int = 300
) -> tuple[np.ndarray, float]:
    """Polish to feasibility at the given per-pair margins; return the state and its radius."""
    xp, _ = al_polish(x, pairs, margins, mu=1e5, outer=outer, maxiter=maxiter, backend="c")
    xp = recenter(xp)
    P, TH, _ = unpack(xp)
    return xp, float(min_enclosing_circle(P, TH)[2])


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-id", required=True)
    ap.add_argument("--source", required=True)
    ap.add_argument("--label", required=True)
    ap.add_argument("--area-target", type=float, default=1e-6)
    ap.add_argument("--robust-shift", type=float, default=1.5e-6)
    ap.add_argument("--sweeps", type=int, default=300)
    ap.add_argument("--polish-outer", type=int, default=30)
    ap.add_argument("--polish-maxiter", type=int, default=300)
    ap.add_argument("--unusable-margin", type=float, default=0.0)
    ap.add_argument(
        "--save-rounded",
        action="store_true",
        help="also write the rounded robust-ceiling state, feasible or not, as rounded.json",
    )
    args = ap.parse_args()

    out = ROOT / "experiments" / "runs" / args.run_id
    out.mkdir(parents=True, exist_ok=True)
    pairs = PairTable.upper(N_SHAPES)
    manifest = {
        "run_id": args.run_id,
        "created_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "method": "rounding-robust tolerance ceiling",
        "command": " ".join([sys.executable, *sys.argv]),
        "config": vars(args),
        "source": args.source,
        "source_sha256": sha256_file(ROOT / args.source),
    }
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    x0 = state_from_placements(read_candidate(ROOT / args.source))
    x_strict, r_strict = polish(
        x0, pairs, np.full(pairs.count, MARGIN), args.polish_outer, args.polish_maxiter
    )
    P, TH, _ = unpack(x_strict)
    sd = np.asarray(pair_clearance(P, TH, pairs))
    kinds: dict[tuple[int, int], str] = {}
    for c in contact_features(P, TH, pairs, tol=CONTACT_TOL):
        a, b = sorted((str(c["feature_i"]), str(c["feature_j"])))
        kinds[(int(c["i"]), int(c["j"]))] = f"{a}-{b}"

    margins = np.full(pairs.count, MARGIN)
    rows = []
    for k in range(pairs.count):
        if float(sd[k]) > CONTACT_TOL:
            continue
        i, j = int(pairs.i[k]), int(pairs.j[k])
        delta = max_penetration(P, TH, k, pairs, args.area_target)
        usable = max(0.0, delta - args.robust_shift)
        margins[k] = -usable if usable > 0.0 else args.unusable_margin
        rows.append({"pair": [i, j], "kind": kinds.get((i, j), "unknown"), "penetration": delta, "usable": usable})
    x_rob, r_rob = polish(x_strict, pairs, margins, args.polish_outer, args.polish_maxiter)
    # Convergence check: every pair must satisfy its margin, otherwise the polished state is
    # not a feasible point of the relaxed problem and its radius is not a ceiling.
    P_rob, TH_rob, _ = unpack(x_rob)
    sd_rob = np.asarray(pair_clearance(P_rob, TH_rob, pairs))
    violation = margins - sd_rob
    worst_violation = float(violation.max())
    violated_pairs = [
        [int(pairs.i[k]), int(pairs.j[k])] for k in np.flatnonzero(violation > 1e-9)
    ]

    placements = to_placements(x_rob)
    rounded = official_score(placements)
    rounded_placements = round_placements(placements)
    P_r = np.array([[p["x"], p["y"]] for p in rounded_placements], dtype=float)
    TH_r = np.array([p["theta"] for p in rounded_placements], dtype=float)
    max_area = float(official_pair_areas(P_r, TH_r, pairs).max())

    best = None
    if rounded.valid and rounded.score is not None:
        best = (float(rounded.score), placements)
    repaired, info = repair_official(placements, max_sweeps=60, seed=0, area_tol=args.area_target)
    refined, _ = refine_official(repaired, max_sweeps=args.sweeps, seed=0, area_tol=args.area_target)
    checked = official_score(refined)
    if checked.valid and checked.score is not None and (best is None or float(checked.score) < best[0]):
        best = (float(checked.score), refined)

    report = {
        "label": args.label,
        "strict_radius": r_strict,
        "robust_ceiling_radius": r_rob,
        "polish_converged": len(violated_pairs) == 0,
        "worst_margin_violation": worst_violation,
        "violated_pairs": violated_pairs,
        "robust_gain": r_strict - r_rob,
        "contacts": len(rows),
        "contacts_without_usable_penetration": [r["pair"] for r in rows if r["usable"] <= 0.0],
        "rounded_valid": bool(rounded.valid),
        "rounded_score": rounded.score,
        "rounded_max_area": max_area,
        "repaired_max_area": info["max_official_area"],
        "grid_score": checked.score,
        "grid_valid": bool(checked.valid),
        "best_score": best[0] if best else None,
        "rows": rows,
    }
    (out / "report.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    if args.save_rounded:
        write_candidate(out / "rounded.json", placements)
    if best is not None:
        write_candidate(out / "candidate.json", best[1])
    append_row(
        run_id=args.run_id,
        timestamp_utc=manifest["created_utc"],
        hypothesis="Round 3 analysis: rounding-robust ceiling of the official-tolerance gain",
        method="robust-ceiling",
        solver_revision=f"uncommitted:{solver_digest()[:12]}",
        scorer_commit=SCORER_COMMIT,
        config_sha256=hashlib.sha256(json.dumps(vars(args), sort_keys=True).encode()).hexdigest(),
        seed="0",
        budget_s="0",
        wall_s="0",
        cpu_s="0",
        best_official_radius=f"{best[0]:.12f}" if best is not None else "",
        valid=str(best is not None).lower(),
        strict_shape_status="",
        candidate_sha256="",
        status="keep" if best is not None else "invalid",
        notes=f"label={args.label}; strict={r_strict:.9f}; robust_ceiling={r_rob:.9f}; rounded_valid={rounded.valid}",
    )
    print(json.dumps({k: v for k, v in report.items() if k != "rows"}, indent=2))


if __name__ == "__main__":
    main()
