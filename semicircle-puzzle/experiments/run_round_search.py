#!/usr/bin/env python
"""Rounding search: simulated annealing on the six-decimal grid (round 3).

The source is any six-decimal candidate, feasible or not.  The search minimises the
radius plus a penalty on the official area above the budget, accepts uphill moves, and
keeps the best state whose areas are all within the budget.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from datetime import UTC, datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from _ledger import SCORER_COMMIT, append_row, solver_digest

from semipack import fast
from semipack.audit import audit_file
from semipack.io import read_candidate, sha256_file, write_candidate
from semipack.lattice import anneal_official
from semipack.tolerance import official_score


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-id", required=True)
    ap.add_argument("--source", required=True)
    ap.add_argument("--label", required=True)
    ap.add_argument("--area-tol", type=float, default=0.996e-6)
    ap.add_argument("--seconds", type=float, default=300.0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--penalty", type=float, default=1e2)
    ap.add_argument("--t-start", type=float, default=2e-6)
    ap.add_argument("--t-end", type=float, default=2e-8)
    ap.add_argument(
        "--hypothesis",
        default="Round 3: a rounding search that accepts uphill moves recovers the slack between the continuous optimum and the best six-decimal state",
    )
    args = ap.parse_args()

    out = ROOT / "experiments" / "runs" / args.run_id
    out.mkdir(parents=True, exist_ok=True)
    manifest = {
        "run_id": args.run_id,
        "created_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "hypothesis": args.hypothesis,
        "method": "simulated annealing over the six-decimal rounding",
        "command": " ".join([sys.executable, *sys.argv]),
        "config": vars(args),
        "config_sha256": hashlib.sha256(json.dumps(vars(args), sort_keys=True).encode()).hexdigest(),
        "source": args.source,
        "source_sha256": sha256_file(ROOT / args.source),
        "solver_revision": f"uncommitted:{solver_digest()[:12]}",
        "scorer_commit": SCORER_COMMIT,
        "kernel": fast.kernel_name(),
    }
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    t0 = time.perf_counter()
    cpu0 = time.process_time()
    best, info = anneal_official(
        read_candidate(ROOT / args.source),
        max_seconds=args.seconds,
        seed=args.seed,
        area_tol=args.area_tol,
        penalty=args.penalty,
        t_start=args.t_start,
        t_end=args.t_end,
    )
    result = official_score(best)
    (out / "search.json").write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8")

    candidate = out / "candidate.json"
    valid = bool(result.valid) and result.score is not None
    radius = ""
    sha = ""
    strict = "none"
    status = "invalid"
    if valid:
        sha = write_candidate(candidate, best)
        audit = audit_file(candidate)
        (out / "audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
        radius = f"{audit['official']['score']:.12f}"
        strict = str(audit["strict_shape_status"])
        status = "keep"
    print(json.dumps({"run_id": args.run_id, "status": status, "radius": radius, "info": info}, indent=2))

    append_row(
        run_id=args.run_id,
        timestamp_utc=manifest["created_utc"],
        hypothesis=args.hypothesis,
        method="rounding-anneal",
        solver_revision=manifest["solver_revision"],
        scorer_commit=SCORER_COMMIT,
        config_sha256=manifest["config_sha256"],
        seed=str(args.seed),
        budget_s=f"{args.seconds:.0f}",
        wall_s=f"{time.perf_counter() - t0:.1f}",
        cpu_s=f"{time.process_time() - cpu0:.1f}",
        best_official_radius=radius,
        valid=str(valid).lower(),
        strict_shape_status=strict,
        candidate_sha256=sha,
        status=status,
        notes=f"label={args.label}; source={args.source}; trials={info['trials']}; start={info['start_radius']:.9f}",
    )


if __name__ == "__main__":
    main()
