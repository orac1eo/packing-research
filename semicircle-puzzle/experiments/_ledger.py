"""Shared helpers for experiment scripts: solver digest and the append-only ledger."""

from __future__ import annotations

import hashlib
from datetime import UTC, datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LEDGER = ROOT / "experiments" / "results.tsv"
SCORER_COMMIT = "78a78626f098cd236f3a09bb2cb242f72951599d"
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


def append_row(**fields: object) -> list[str]:
    """Append one ledger row; columns that are not given are written empty."""
    row = [str(fields.get(column, "")) for column in COLUMNS]
    with LEDGER.open("a", encoding="utf-8") as fh:
        fh.write("\t".join(row) + "\n")
    return row


def now_utc() -> str:
    """Current UTC time in the ledger's format."""
    return datetime.now(UTC).isoformat(timespec="seconds")
