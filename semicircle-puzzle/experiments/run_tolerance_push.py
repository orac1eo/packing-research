#!/usr/bin/env python
"""Push the official-tolerance exploitation of one basin (round 2, H7).

The tolerance polish is run at a higher area target and with more rounds than
in round 1, then the result is refined on the six-decimal grid under the
official criterion.  Only officially valid candidates are kept.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
import traceback
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np
from _ledger import SCORER_COMMIT, append_row, now_utc, solver_digest

from semipack import fast
from semipack.audit import audit_file
from semipack.geometry import PairTable, pair_clearance
from semipack.io import sha256_file, to_placements, write_candidate
from semipack.lattice import refine_official, repair_official
from semipack.model import N_SHAPES, unpack
from semipack.official_search import state_from_candidate
from semipack.tolerance import AREA_TOL, official_pair_areas, tolerance_polish


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-id", required=True)
    ap.add_argument("--source", required=True)
    ap.add_argument("--target", type=float, default=0.99e-6)
    ap.add_argument("--rounds", type=int, default=60)
    ap.add_argument("--sweeps", type=int, default=300)
    ap.add_argument("--penalty", type=float, default=1e6)
    ap.add_argument(
        "--area-tol",
        type=float,
        default=AREA_TOL,
        help="largest official area the final candidate may have; the server accepts less than the local limit",
    )
    ap.add_argument("--rounding-aware", action="store_true")
    ap.add_argument(
        "--continue-depths",
        action="store_true",
        help="start the polish from the penetration depths of the source instead of strict feasibility",
    )
    ap.add_argument(
        "--hypothesis",
        default="H7: using the full tolerance target with more rounds and a longer lattice refinement lowers the official radius by at least 2e-6",
    )
    args = ap.parse_args()

    out = ROOT / "experiments" / "runs" / args.run_id
    out.mkdir(parents=True, exist_ok=True)
    pairs = PairTable.upper(N_SHAPES)
    digest = solver_digest()
    manifest = {
        "run_id": args.run_id,
        "created_utc": now_utc(),
        "hypothesis": args.hypothesis,
        "method": "full-tolerance polish and official lattice refinement",
        "command": " ".join([sys.executable, *sys.argv]),
        "config": vars(args),
        "config_sha256": hashlib.sha256(json.dumps(vars(args), sort_keys=True).encode()).hexdigest(),
        "source": args.source,
        "source_sha256": sha256_file(ROOT / args.source),
        "solver_revision": f"uncommitted:{digest[:12]}",
        "solver_sha256": digest,
        "scorer_commit": SCORER_COMMIT,
        "kernel": fast.kernel_name(),
    }
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    status = "invalid"
    crashed = False
    info: dict[str, object] = {}
    t0 = time.perf_counter()
    cpu0 = time.process_time()
    with (out / "run.log").open("w", encoding="utf-8") as log:

        def note(line: str) -> None:
            log.write(f"[{time.strftime('%H:%M:%S')}] {line}\n")
            log.flush()

        note(f"source {args.source} target {args.target:.3e} rounds {args.rounds} sweeps {args.sweeps}")
        try:
            state = state_from_candidate(ROOT / args.source)
            margins = None
            if args.continue_depths:
                P, TH, _ = unpack(state)
                sd = pair_clearance(P, TH, pairs)
                margins = np.where(sd < 0.0, sd, 5e-6)
                note(f"continuing from {int((sd < 0.0).sum())} penetrating pairs")
            res = tolerance_polish(
                state,
                pairs,
                target=args.target,
                rounds=args.rounds,
                verify=True,
                log=note,
                margins=margins,
                rounding_aware=args.rounding_aware,
                area_budget=args.area_tol,
            )
            (out / "last_state.json").write_text(
                json.dumps([float(v) for v in res.state]) + "\n", encoding="utf-8"
            )
            from semipack.tolerance import official_score

            def under_budget(placements: list[dict[str, float]]) -> bool:
                """True when every pair leaves the area margin that the server needs."""
                P = np.array([[p["x"], p["y"]] for p in placements], dtype=float)
                TH = np.array([p["theta"] for p in placements], dtype=float)
                return float(official_pair_areas(P, TH, pairs).max()) <= args.area_tol

            best: tuple[float, list[dict[str, float]]] | None = None
            if res.placements is not None and under_budget(res.placements):
                note(f"polish score {res.score:.12f}")
                best = (float(res.score), res.placements)
            elif res.placements is not None:
                note(f"polish score {res.score:.12f} is over the area budget; using the grid path")
            else:
                note("no officially valid state after the polish; trying the grid repair")
            # Six-decimal rounding can push a pair over the tolerance, so the last polished
            # state is projected onto the grid and then descended under the official criterion.
            repaired, repair_info = repair_official(
                to_placements(res.state), max_sweeps=60, seed=0, area_tol=args.area_tol
            )
            note(f"repair {repair_info}")
            # The hard-constraint descent also starts from a state above the budget: its
            # objective is infinite there, so the first move that lands inside is accepted.
            refined, info = refine_official(repaired, max_sweeps=args.sweeps, seed=0, area_tol=args.area_tol)
            note(f"lattice {info}")
            if float(info["max_official_area"]) > args.area_tol:
                # No single-step move landed inside the budget: price the excess into the
                # objective and let the descent trade radius for feasibility.
                refined, info = refine_official(
                    repaired, max_sweeps=args.sweeps, seed=0, area_tol=args.area_tol, penalty=args.penalty
                )
                note(f"penalised descent {info}")
            checked = official_score(refined)
            note(f"grid result valid={checked.valid} score={checked.score}")
            if (
                checked.valid
                and checked.score is not None
                and under_budget(refined)
                and (best is None or float(checked.score) < best[0])
            ):
                best = (float(checked.score), refined)
            if best is not None:
                write_candidate(out / "candidate.json", best[1])
                status = "keep"
        except Exception:  # noqa: BLE001 - a crash is a recorded outcome
            note(traceback.format_exc())
            status = "crash"
            crashed = True
        note(f"end status={status}")

    candidate = out / "candidate.json"
    valid = False
    radius = ""
    sha = ""
    strict = "none"
    if candidate.exists():
        audit = audit_file(candidate)
        (out / "audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
        valid = bool(audit["official"]["valid"])
        radius = f"{audit['official']['score']:.12f}" if valid else ""
        sha = sha256_file(candidate)
        strict = str(audit["strict_shape_status"])
        if not valid:
            status = "invalid"
    elif not crashed:
        status = "invalid"
    append_row(
        run_id=args.run_id,
        timestamp_utc=manifest["created_utc"],
        hypothesis=args.hypothesis,
        method="tolerance-push",
        solver_revision=manifest["solver_revision"],
        scorer_commit=SCORER_COMMIT,
        config_sha256=manifest["config_sha256"],
        seed="0",
        budget_s=f"{time.perf_counter() - t0:.0f}",
        wall_s=f"{time.perf_counter() - t0:.1f}",
        cpu_s=f"{time.process_time() - cpu0:.1f}",
        best_official_radius=radius,
        valid=str(valid).lower(),
        strict_shape_status=strict,
        candidate_sha256=sha,
        status=status,
        notes=f"source={args.source}; target={args.target:.3e}; rounds={args.rounds}; sweeps={args.sweeps}; penalty={args.penalty:.0e}; rounding_aware={args.rounding_aware}; area_tol={args.area_tol:.3e}",
    )
    print(json.dumps({"run_id": args.run_id, "status": status, "radius": radius, "sha256": sha, "info": info}))


if __name__ == "__main__":
    main()
