#!/usr/bin/env python
"""Rank pooled local minima by their official-tolerance radius (round 2, H6).

Every pooled state of the given pool directories is polished with a short
tolerance polish and ranked by the resulting radius.  The best few are polished
again with judge verification; the best officially valid candidate is stored,
audited and written to the ledger.  The contact-type census of every screened
state is recorded for the round-2 contact analysis.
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
from semipack.geometry import PairTable, contact_features
from semipack.io import write_candidate
from semipack.model import N_SHAPES, unpack
from semipack.tolerance import DEFAULT_TARGET, tolerance_polish

CONTACT_TOL = 1e-4


def census(P: np.ndarray, TH: np.ndarray, pairs: PairTable) -> dict[str, int]:
    """Count near contacts by type (clearance at most CONTACT_TOL)."""
    kinds: dict[str, int] = {"arc-arc": 0, "arc-flat": 0, "flat-flat": 0}
    for c in contact_features(P, TH, pairs, tol=CONTACT_TOL):
        a, b = sorted((str(c["feature_i"]), str(c["feature_j"])))
        key = f"{a}-{b}"
        kinds[key] = kinds.get(key, 0) + 1
    return kinds


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-id", required=True)
    ap.add_argument("--pools", nargs="+", required=True)
    ap.add_argument("--max-members", type=int, default=150)
    ap.add_argument("--screen-rounds", type=int, default=10)
    ap.add_argument("--top", type=int, default=10)
    ap.add_argument("--verify-rounds", type=int, default=26)
    ap.add_argument("--target", type=float, default=DEFAULT_TARGET)
    ap.add_argument(
        "--hypothesis",
        default="H6: ranking distinct local minima by their official-tolerance radius beats the public record",
    )
    args = ap.parse_args()

    out = ROOT / "experiments" / "runs" / args.run_id
    out.mkdir(parents=True, exist_ok=True)
    pairs = PairTable.upper(N_SHAPES)
    digest = solver_digest()
    config = json.dumps(vars(args), sort_keys=True)
    manifest = {
        "run_id": args.run_id,
        "created_utc": now_utc(),
        "hypothesis": args.hypothesis,
        "method": "official-tolerance ranking of pooled local minima",
        "command": " ".join([sys.executable, *sys.argv]),
        "config": vars(args),
        "config_sha256": hashlib.sha256(config.encode()).hexdigest(),
        "solver_revision": f"uncommitted:{digest[:12]}",
        "solver_sha256": digest,
        "scorer_commit": SCORER_COMMIT,
        "kernel": fast.kernel_name(),
    }

    members: list[dict[str, object]] = []
    for pool in args.pools:
        pool_dir = Path(pool)
        if not pool_dir.is_absolute():
            pool_dir = ROOT / pool_dir
        index = json.loads((pool_dir / "index.json").read_text(encoding="utf-8"))
        for entry in index:
            members.append(
                {
                    "source": str(pool_dir.relative_to(ROOT) / entry["file"]),
                    "proxy_radius": float(entry["proxy_radius"]),
                }
            )
    members.sort(key=lambda m: m["proxy_radius"])
    members = members[: args.max_members]
    manifest["members"] = len(members)
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    ranking: list[dict[str, object]] = []
    states: list[tuple[float, np.ndarray, int]] = []
    best: tuple[float, list[dict[str, float]]] | None = None
    status = "crash"
    t0 = time.perf_counter()
    cpu0 = time.process_time()
    with (out / "run.log").open("w", encoding="utf-8") as log:

        def note(line: str) -> None:
            log.write(f"[{time.strftime('%H:%M:%S')}] {line}\n")
            log.flush()

        note(f"pools {args.pools}; members {len(members)}; target {args.target:.3e}")
        for number, member in enumerate(members):
            try:
                state = np.array(json.loads((ROOT / str(member["source"])).read_text(encoding="utf-8")))
                res = tolerance_polish(
                    state, pairs, target=args.target, rounds=args.screen_rounds, verify=False
                )
            except Exception:  # noqa: BLE001 - one bad pool member must not stop the ranking
                note(f"member {number} failed: {traceback.format_exc().splitlines()[-1]}")
                ranking.append({**member, "error": True})
                continue
            P, TH, _ = unpack(res.state)
            entry = {
                **member,
                "screened_radius": float(res.radius),
                "max_area": float(res.areas.max()),
                "contacts": census(P, TH, pairs),
            }
            ranking.append(entry)
            states.append((float(res.radius), res.state, number))
            if number % 10 == 0:
                note(f"screened {number}/{len(members)}  radius {res.radius:.9f}")
        states.sort(key=lambda item: item[0])
        for rank, (radius, state, number) in enumerate(states[: args.top]):
            checked = tolerance_polish(
                state, pairs, target=args.target, rounds=args.verify_rounds, verify=True
            )
            entry = ranking[number]
            entry["verified_score"] = float(checked.score) if checked.placements is not None else None
            note(f"verify rank {rank}  screened {radius:.9f}  score {entry['verified_score']}")
            if checked.placements is not None and (best is None or checked.score < best[0]):
                best = (float(checked.score), checked.placements)
        status = "keep" if best is not None else "invalid"
        note(f"end status={status}")

    ranking.sort(key=lambda e: e.get("screened_radius", float("inf")))
    (out / "ranking.json").write_text(json.dumps(ranking, indent=2) + "\n", encoding="utf-8")

    candidate = out / "candidate.json"
    valid = False
    radius = ""
    sha = ""
    strict = "none"
    if best is not None:
        sha = write_candidate(candidate, best[1])
        audit = audit_file(candidate)
        (out / "audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
        valid = bool(audit["official"]["valid"])
        radius = f"{audit['official']['score']:.12f}" if valid else ""
        strict = str(audit["strict_shape_status"])
        if not valid:
            status = "invalid"
    append_row(
        run_id=args.run_id,
        timestamp_utc=manifest["created_utc"],
        hypothesis=args.hypothesis,
        method="pool-rank",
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
        notes=f"members={len(members)}; screened={len(states)}; verified={min(args.top, len(states))}",
    )
    print(json.dumps({"run_id": args.run_id, "status": status, "radius": radius, "sha256": sha}))


if __name__ == "__main__":
    main()
