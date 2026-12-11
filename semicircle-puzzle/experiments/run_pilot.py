#!/usr/bin/env python
"""Run one predeclared search pilot.

Writes the run manifest before execution, then the search log, the best
candidate, its official score, an independent audit and one ledger row.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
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
from semipack.io import sha256_file
from semipack.search import SearchConfig, run_search

SCORER_COMMIT = "78a78626f098cd236f3a09bb2cb242f72951599d"
LEDGER = ROOT / "experiments" / "results.tsv"
COLUMNS = [
    "run_id", "timestamp_utc", "hypothesis", "method", "solver_revision", "scorer_commit", "config_sha256",
    "seed", "budget_s", "wall_s", "cpu_s", "best_official_radius", "valid", "strict_shape_status",
    "candidate_sha256", "status", "notes",
]


def solver_digest() -> str:
    """SHA-256 over the solver sources (the working tree is not committed)."""
    h = hashlib.sha256()
    for path in sorted((ROOT / "src" / "semipack").iterdir()):
        if path.suffix in {".py", ".c"}:
            h.update(path.name.encode())
            h.update(path.read_bytes())
    return h.hexdigest()


def cpu_model() -> str:
    try:
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                return line.split(":", 1)[1].strip()
    except OSError:
        pass
    return platform.processor() or "unknown"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-id", required=True)
    ap.add_argument("--hypothesis", required=True)
    ap.add_argument("--method", required=True)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--budget", type=float, default=300.0)
    ap.add_argument("--schedule", default="1,10,100,1000")
    ap.add_argument("--move-weights", default="0.3,0.4,0.15,0.15")
    ap.add_argument("--temperature", type=float, default=0.004)
    ap.add_argument("--init", default="random")
    ap.add_argument("--pool-threshold", type=float, default=None)
    ap.add_argument("--pool-max", type=int, default=200)
    ap.add_argument("--out-root", default=str(ROOT / "experiments" / "runs"))
    ap.add_argument("--no-ledger", action="store_true")
    args = ap.parse_args()

    out = Path(args.out_root) / args.run_id
    out.mkdir(parents=True, exist_ok=True)
    cfg = SearchConfig(
        seed=args.seed,
        budget_s=args.budget,
        schedule=tuple(float(v) for v in args.schedule.split(",")),
        move_weights=tuple(float(v) for v in args.move_weights.split(",")),
        temperature=args.temperature,
        init=args.init,
        pool_threshold=args.pool_threshold,
        pool_max=args.pool_max,
    )
    config = json.dumps(cfg.__dict__, sort_keys=True)
    digest = solver_digest()
    manifest = {
        "run_id": args.run_id,
        "created_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "hypothesis": args.hypothesis,
        "method": args.method,
        "command": " ".join([sys.executable, *sys.argv]),
        "config": cfg.__dict__,
        "config_sha256": hashlib.sha256(config.encode()).hexdigest(),
        "solver_revision": f"uncommitted:{digest[:12]}",
        "solver_sha256": digest,
        "scorer_commit": SCORER_COMMIT,
        "kernel": fast.kernel_name(),
        "hardware": {"cpu": cpu_model(), "cores": os.cpu_count(), "platform": platform.platform()},
        "inputs": {
            "vendor/official/solution.json": sha256_file(ROOT / "vendor" / "official" / "solution.json"),
            "solutions/published_rorz.json": sha256_file(ROOT / "solutions" / "published_rorz.json"),
        },
        "budget": {"wall_s": args.budget, "processes": 1},
    }
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    log_path = out / "run.log"
    status = "crash"
    summary: dict[str, object] = {}
    with log_path.open("w", encoding="utf-8") as log_file:
        def log(line: str) -> None:
            stamp = time.strftime("%H:%M:%S")
            log_file.write(f"[{stamp}] {line}\n")
            log_file.flush()

        log(f"start {manifest['command']}")
        try:
            summary = run_search(cfg, out, log=log)
            status = "keep"
        except Exception:  # noqa: BLE001 - a crash is a recorded outcome
            log(traceback.format_exc())
            status = "crash"
        log(f"end status={status}")

    candidate = out / "candidate.json"
    audit: dict[str, object] = {}
    valid = False
    radius = ""
    sha = ""
    strict = "none"
    if candidate.exists():
        audit = audit_file(candidate)
        (out / "audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
        valid = bool(audit["official"]["valid"])  # type: ignore[index]
        radius = f"{audit['official']['score']:.12f}" if valid else ""  # type: ignore[index]
        sha = sha256_file(candidate)
        strict = str(audit["strict_shape_status"])
        if not valid:
            status = "invalid"
    else:
        status = "invalid" if status != "crash" else status

    wall = float(summary.get("wall_s", 0.0))
    cpu = float(summary.get("cpu_s", 0.0))
    notes = (
        f"steps={summary.get('steps', 0)}; relaxations={summary.get('relaxations', 0)};"
        f" checkpoints={summary.get('checkpoints', 0)}; proxy={summary.get('best_proxy_radius', '')}"
    )
    row = [
        args.run_id, manifest["created_utc"], args.hypothesis, args.method, manifest["solver_revision"],
        SCORER_COMMIT, manifest["config_sha256"], str(args.seed), f"{args.budget:.0f}", f"{wall:.1f}",
        f"{cpu:.1f}", radius, str(valid).lower(), strict, sha, status, notes,
    ]
    if not args.no_ledger:
        with LEDGER.open("a", encoding="utf-8") as fh:
            fh.write("\t".join(row) + "\n")
    print(json.dumps({"run_id": args.run_id, "status": status, "radius": radius, "wall_s": wall, "cpu_s": cpu}))


if __name__ == "__main__":
    main()
