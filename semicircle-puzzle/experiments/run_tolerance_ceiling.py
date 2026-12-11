#!/usr/bin/env python
"""Ceiling of the official-tolerance gain of a basin (round 3, analysis only).

For a strictly feasible packing the script measures, contact by contact, how
much radius is gained when that contact alone may penetrate up to the official
area tolerance, and it compares the sum of those gains with a single polish in
which every contact may penetrate.  The result is the structure of the
tolerance gain: which contacts carry it, whether the gains add up, and how far
the achieved gain is from the ceiling.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
from _ledger import SCORER_COMMIT, append_row, now_utc, solver_digest

from semipack import fast
from semipack.geometry import PairTable, min_enclosing_circle, pair_clearance
from semipack.io import read_candidate, sha256_file, state_from_placements
from semipack.model import N_SHAPES, unpack
from semipack.relax import al_polish, recenter
from semipack.tolerance import AREA_TOL

MARGIN = 5e-6
CONTACT_TOL = 1e-4


def pair_area(Pi: np.ndarray, THi: float, Pj: np.ndarray, THj: float) -> float:
    """Official polygon intersection area of one pair."""
    from semicircle_packing.geometry import Semicircle, semicircle_polygon

    a = semicircle_polygon(Semicircle(float(Pi[0]), float(Pi[1]), float(THi)))
    b = semicircle_polygon(Semicircle(float(Pj[0]), float(Pj[1]), float(THj)))
    return float(a.intersection(b).area)


def max_penetration(P: np.ndarray, TH: np.ndarray, k: int, pairs: PairTable) -> float:
    """Relative normal displacement at which pair k reaches the area tolerance."""
    i, j = int(pairs.i[k]), int(pairs.j[k])
    g = pair_clearance(P, TH, pairs, grad=True)
    u = np.array([float(g.ux[k]), float(g.uy[k])])

    def area(t: float) -> float:
        return pair_area(P[i] + 0.5 * t * u, TH[i], P[j] - 0.5 * t * u, TH[j])

    lo, hi = 0.0, 2e-3
    if area(hi) <= AREA_TOL:
        return hi
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if area(mid) < AREA_TOL:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def polish(x: np.ndarray, pairs: PairTable, margins: np.ndarray) -> tuple[np.ndarray, float]:
    """Polish to feasibility at the given per-pair margins; return the state and its radius."""
    xp, _ = al_polish(x, pairs, margins, mu=1e5, outer=30, maxiter=300, backend="c")
    xp = recenter(xp)
    P, TH, _ = unpack(xp)
    return xp, float(min_enclosing_circle(P, TH)[2])


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-id", required=True)
    ap.add_argument("--source", required=True)
    ap.add_argument("--label", required=True)
    ap.add_argument("--achieved", type=float, default=None, help="officially valid radius already reached")
    ap.add_argument(
        "--margin",
        type=float,
        default=MARGIN,
        help="clearance margin of the strict baseline; use a tiny value to match a lattice-refined candidate",
    )
    args = ap.parse_args()

    out = ROOT / "experiments" / "runs" / args.run_id
    out.mkdir(parents=True, exist_ok=True)
    pairs = PairTable.upper(N_SHAPES)
    digest = solver_digest()
    manifest = {
        "run_id": args.run_id,
        "created_utc": now_utc(),
        "method": "per-contact tolerance ceiling",
        "command": " ".join([sys.executable, *sys.argv]),
        "config": vars(args),
        "config_sha256": hashlib.sha256(json.dumps(vars(args), sort_keys=True).encode()).hexdigest(),
        "source": args.source,
        "source_sha256": sha256_file(ROOT / args.source),
        "solver_revision": f"uncommitted:{digest[:12]}",
        "scorer_commit": SCORER_COMMIT,
        "kernel": fast.kernel_name(),
    }
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    x0 = state_from_placements(read_candidate(ROOT / args.source))
    base = np.full(pairs.count, args.margin)
    x_strict, r_strict = polish(x0, pairs, base)
    P, TH, _ = unpack(x_strict)
    g = pair_clearance(P, TH, pairs, grad=True)
    sd = np.asarray(g.sd)
    active = [k for k in range(pairs.count) if float(sd[k]) <= CONTACT_TOL]

    # Sanity check of the normal convention: moving shape i along +u must lower the clearance.
    k0 = active[0]
    i0 = int(pairs.i[k0])
    u0 = np.array([float(g.ux[k0]), float(g.uy[k0])])
    P2 = P.copy()
    P2[i0] = P2[i0] + 1e-6 * u0
    shift = float(pair_clearance(P2, TH, pairs)[k0]) - float(sd[k0])
    if shift > 0.0:
        raise SystemExit(f"normal convention is inverted (clearance changed by {shift:.3e})")

    rows = []
    for k in active:
        delta = max_penetration(P, TH, k, pairs)
        margins = base.copy()
        margins[k] = -delta
        _, r = polish(x_strict, pairs, margins)
        rows.append(
            {
                "pair": [int(pairs.i[k]), int(pairs.j[k])],
                "clearance": float(sd[k]),
                "max_penetration": delta,
                "radius": r,
                "gain": r_strict - r,
            }
        )
    rows.sort(key=lambda row: -row["gain"])

    all_margins = base.copy()
    for row, k in zip(sorted(rows, key=lambda r: r["pair"]), sorted(active, key=lambda k: (int(pairs.i[k]), int(pairs.j[k])))):
        all_margins[k] = -row["max_penetration"]
    _, r_all = polish(x_strict, pairs, all_margins)

    total = float(sum(row["gain"] for row in rows))
    achieved_gain = (r_strict - args.achieved) if args.achieved is not None else None
    report = {
        "label": args.label,
        "source": args.source,
        "strict_radius": r_strict,
        "contacts": len(rows),
        "sum_of_single_gains": total,
        "all_contacts_radius": r_all,
        "all_contacts_gain": r_strict - r_all,
        "achieved_radius": args.achieved,
        "achieved_gain": achieved_gain,
        "efficiency_vs_sum": (achieved_gain / total) if achieved_gain is not None and total > 0 else None,
        "efficiency_vs_all": (achieved_gain / (r_strict - r_all)) if achieved_gain is not None else None,
        "rows": rows,
    }
    (out / "ceiling.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k: v for k, v in report.items() if k != "rows"}, indent=2))
    print("top contacts by single gain:")
    for row in rows[:8]:
        print(f"  pair {row['pair']}  penetration {row['max_penetration']:.3e}  gain {row['gain']:.3e}")

    append_row(
        run_id=args.run_id,
        timestamp_utc=manifest["created_utc"],
        hypothesis="Round 3 analysis: how much radius can the official tolerance still buy in this basin",
        method="tolerance-ceiling",
        solver_revision=manifest["solver_revision"],
        scorer_commit=SCORER_COMMIT,
        config_sha256=manifest["config_sha256"],
        seed="0",
        budget_s="0",
        wall_s="0",
        cpu_s="0",
        best_official_radius=f"{r_strict:.12f}",
        valid="",
        strict_shape_status="strict",
        candidate_sha256="",
        status="keep",
        notes=(
            f"label={args.label}; contacts={len(rows)}; sum_single={total:.3e}; "
            f"all_contacts_gain={r_strict - r_all:.3e}; achieved_gain={achieved_gain}"
        ),
    )


if __name__ == "__main__":
    main()
