#!/usr/bin/env python
"""Run the precision stage (H4) on the best strict candidate of the round.

Produces two candidates in one run directory:

* `strict.json`: the source candidate after lattice refinement under the
  strict criterion (every pair clearance non-negative);
* `official.json`: the same basin after the official-tolerance polish and a
  lattice refinement under the official criterion.

Each gets its own official score, independent audit and ledger row.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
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
from semipack.io import read_candidate, sha256_file, state_from_placements, write_candidate
from semipack.lattice import refine_official, refine_strict
from semipack.model import N_SHAPES
from semipack.tolerance import tolerance_polish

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
    ap.add_argument("--source", required=True, help="best strict candidate of the round")
    ap.add_argument("--budget", type=float, default=600.0)
    ap.add_argument("--strict-out", default="")
    ap.add_argument("--official-out", default="")
    args = ap.parse_args()

    out = ROOT / "experiments" / "runs" / args.run_id
    out.mkdir(parents=True, exist_ok=True)
    pairs = PairTable.upper(N_SHAPES)
    digest = solver_digest()
    manifest = {
        "run_id": args.run_id,
        "created_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "hypothesis": "H4: tolerance-aware polish and lattice refinement lower the official radius",
        "method": "strict lattice refinement; official-tolerance polish with per-pair allowances; official lattice refinement",
        "command": " ".join([sys.executable, *sys.argv]),
        "source": args.source,
        "source_sha256": sha256_file(ROOT / args.source),
        "solver_revision": f"uncommitted:{digest[:12]}",
        "solver_sha256": digest,
        "scorer_commit": SCORER_COMMIT,
        "kernel": fast.kernel_name(),
        "budget": {"wall_s": args.budget, "processes": 1},
    }
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    rows = []
    t0 = time.perf_counter()
    with (out / "run.log").open("w", encoding="utf-8") as log:

        def note(line: str) -> None:
            log.write(f"[{time.strftime('%H:%M:%S')}] {line}\n")
            log.flush()

        note(f"source {args.source}")
        try:
            t = time.perf_counter()
            strict, info = refine_strict(read_candidate(ROOT / args.source), max_sweeps=120, seed=0)
            write_candidate(out / "strict.json", strict)
            note(f"strict lattice refinement {info} ({time.perf_counter() - t:.1f}s)")

            t = time.perf_counter()
            best, score, areas, _state, _radius = tolerance_polish(
                state_from_placements(strict), pairs, rounds=30, log=note
            )
            note(f"tolerance polish best official score {score} max area {areas.max():.3e} ({time.perf_counter() - t:.1f}s)")
            official = None
            if best is not None:
                t = time.perf_counter()
                official, info2 = refine_official(best, max_sweeps=40, seed=0)
                write_candidate(out / "official.json", official)
                note(f"official lattice refinement {info2} ({time.perf_counter() - t:.1f}s)")
        except Exception:  # noqa: BLE001 - a crash is a recorded outcome
            note(traceback.format_exc())

        wall = time.perf_counter() - t0
        cpu = time.process_time()
        for name, label in (("strict.json", "strict-lattice"), ("official.json", "official-tolerance")):
            path = out / name
            if not path.exists():
                continue
            audit = audit_file(path)
            (out / f"audit_{name.split('.')[0]}.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
            valid = bool(audit["official"]["valid"])
            radius = f"{audit['official']['score']:.12f}" if valid else ""
            rows.append([
                args.run_id + ("_strict" if name == "strict.json" else "_official"),
                manifest["created_utc"], manifest["hypothesis"], label, manifest["solver_revision"], SCORER_COMMIT,
                manifest["source_sha256"], "0", f"{args.budget:.0f}", f"{wall:.1f}", f"{cpu:.1f}", radius,
                str(valid).lower(), str(audit["strict_shape_status"]), sha256_file(path),
                "keep" if valid else "invalid", f"source={args.source}",
            ])
            note(f"{label}: valid={valid} radius={radius} strict={audit['strict_shape_status']}")
        note(f"end wall={wall:.1f}s")

    with LEDGER.open("a", encoding="utf-8") as fh:
        for row in rows:
            fh.write("\t".join(row) + "\n")
    if args.strict_out and (out / "strict.json").exists():
        shutil.copyfile(out / "strict.json", ROOT / args.strict_out)
    if args.official_out and (out / "official.json").exists():
        shutil.copyfile(out / "official.json", ROOT / args.official_out)
    print(json.dumps({"run_id": args.run_id, "rows": rows}, indent=1))


if __name__ == "__main__":
    main()
