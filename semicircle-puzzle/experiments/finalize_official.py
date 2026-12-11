#!/usr/bin/env python
"""Finalise the official-tolerance candidate of round 1.

Takes the best officially valid candidate among the precision stage and the
tolerance hops, refines it on the six-decimal grid under the official
criterion, validates it with the frozen judge, audits it and appends a ledger
row.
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
from semipack.io import read_candidate, sha256_file, write_candidate
from semipack.lattice import refine_official
from semipack.tolerance import official_score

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
    ap.add_argument("--run-id", default="r1_h5_finalize")
    ap.add_argument("--sources", nargs="+", required=True)
    ap.add_argument("--out", default="solutions/round1_official.json")
    args = ap.parse_args()

    out = ROOT / "experiments" / "runs" / args.run_id
    out.mkdir(parents=True, exist_ok=True)
    digest = solver_digest()
    manifest = {
        "run_id": args.run_id,
        "created_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "hypothesis": "H5 (post hoc): the best tolerance-hop candidate improves further on the six-decimal grid",
        "method": "official-criterion lattice refinement of the best officially valid candidate",
        "command": " ".join([sys.executable, *sys.argv]),
        "sources": args.sources,
        "solver_revision": f"uncommitted:{digest[:12]}",
        "solver_sha256": digest,
        "scorer_commit": SCORER_COMMIT,
        "kernel": fast.kernel_name(),
    }
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    status = "crash"
    info: dict[str, object] = {}
    t0 = time.perf_counter()
    cpu0 = time.process_time()
    with (out / "run.log").open("w", encoding="utf-8") as log:

        def note(line: str) -> None:
            log.write(f"[{time.strftime('%H:%M:%S')}] {line}\n")
            log.flush()

        best_path = None
        best_score = float("inf")
        for src in args.sources:
            path = ROOT / src
            result = official_score(read_candidate(path))
            note(f"source {src}: valid={result.valid} score={result.score}")
            if result.valid and result.score is not None and float(result.score) < best_score:
                best_path, best_score = path, float(result.score)
        if best_path is None:
            note("no officially valid source")
        else:
            try:
                refined, info = refine_official(read_candidate(best_path), max_sweeps=60, seed=0)
                write_candidate(out / "candidate.json", refined)
                result = official_score(refined)
                note(f"lattice refinement from {best_path.name}: {info}; valid={result.valid} score={result.score}")
                status = "keep" if result.valid else "invalid"
            except Exception:  # noqa: BLE001
                note(traceback.format_exc())
        note(f"end status={status} wall={time.perf_counter() - t0:.1f}s")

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
        if valid:
            shutil.copyfile(candidate, ROOT / args.out)
            (ROOT / "experiments" / "audits" / "round1_official.audit.json").write_text(
                json.dumps(audit, indent=2) + "\n", encoding="utf-8"
            )
    row = [
        args.run_id, manifest["created_utc"], manifest["hypothesis"], "official-lattice-final", digest[:12],
        SCORER_COMMIT, sha256_file(ROOT / args.sources[0]), "0", "0", f"{time.perf_counter() - t0:.1f}",
        f"{time.process_time() - cpu0:.1f}", radius, str(valid).lower(), strict, sha, status,
        "sources=" + ",".join(args.sources),
    ]
    with LEDGER.open("a", encoding="utf-8") as fh:
        fh.write("\t".join(row) + "\n")
    print(json.dumps({"run_id": args.run_id, "status": status, "radius": radius, "sha256": sha, "info": info}))


if __name__ == "__main__":
    main()
