#!/usr/bin/env python
"""Run a tolerance-landscape hop (post-hoc round-1 addition, labelled as such)."""

from __future__ import annotations

import argparse
import hashlib
import json
import platform
import sys
import time
import traceback
from datetime import UTC, datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from semipack import fast
from semipack.audit import audit_file
from semipack.geometry import PairTable
from semipack.io import sha256_file
from semipack.model import N_SHAPES
from semipack.official_search import ToleranceHopConfig, state_from_candidate, tolerance_hop
from semipack.tolerance import DEFAULT_TARGET

SCORER_COMMIT = "78a78626f098cd236f3a09bb2cb242f72951599d"
LEDGER = ROOT / "experiments" / "results.tsv"


def solver_digest() -> str:
    h = hashlib.sha256()
    for path in sorted((ROOT / "src" / "semipack").iterdir()):
        if path.suffix in {".py", ".c"}:
            h.update(path.name.encode())
            h.update(path.read_bytes())
    return h.hexdigest()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-id", required=True)
    ap.add_argument("--source", required=True)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--budget", type=float, default=480.0)
    ap.add_argument("--target", type=float, default=DEFAULT_TARGET)
    ap.add_argument(
        "--hypothesis",
        default="H5 (post hoc, not predeclared): hopping in the official-tolerance landscape finds a lower officially valid radius than a single tolerance polish",
    )
    args = ap.parse_args()

    out = ROOT / "experiments" / "runs" / args.run_id
    out.mkdir(parents=True, exist_ok=True)
    cfg = ToleranceHopConfig(seed=args.seed, budget_s=args.budget, target=args.target)
    digest = solver_digest()
    manifest = {
        "run_id": args.run_id,
        "created_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "hypothesis": args.hypothesis,
        "method": "tolerance-landscape basin hopping with small kicks",
        "command": " ".join([sys.executable, *sys.argv]),
        "config": cfg.__dict__,
        "source": args.source,
        "source_sha256": sha256_file(ROOT / args.source),
        "solver_revision": f"uncommitted:{digest[:12]}",
        "solver_sha256": digest,
        "scorer_commit": SCORER_COMMIT,
        "kernel": fast.kernel_name(),
        "hardware": {"platform": platform.platform()},
        "budget": {"wall_s": args.budget, "processes": 1},
    }
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    summary: dict[str, object] = {}
    status = "crash"
    with (out / "run.log").open("w", encoding="utf-8") as log:

        def note(line: str) -> None:
            log.write(f"[{time.strftime('%H:%M:%S')}] {line}\n")
            log.flush()

        note(f"source {args.source}")
        try:
            summary = tolerance_hop(
                state_from_candidate(ROOT / args.source), PairTable.upper(N_SHAPES), cfg, out, log=note
            )
            status = "keep"
        except Exception:  # noqa: BLE001
            note(traceback.format_exc())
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
    elif status != "crash":
        status = "invalid"
    row = [
        args.run_id, manifest["created_utc"], manifest["hypothesis"], "tolerance-hop", manifest["solver_revision"],
        SCORER_COMMIT, manifest["source_sha256"], str(args.seed), f"{args.budget:.0f}",
        f"{float(summary.get('wall_s', 0.0)):.1f}", f"{float(summary.get('cpu_s', 0.0)):.1f}", radius,
        str(valid).lower(), strict, sha, status, f"trials={summary.get('trials', 0)}; source={args.source}",
    ]
    with LEDGER.open("a", encoding="utf-8") as fh:
        fh.write("\t".join(row) + "\n")
    print(json.dumps({"run_id": args.run_id, "status": status, "radius": radius}))


if __name__ == "__main__":
    main()
