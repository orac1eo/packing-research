#!/usr/bin/env python
"""Save a redacted snapshot of the public packing leaderboard.

No credential is used.  Only rank, score, attempt count and creation time are
stored. Entries are linked to our redacted receipts by score and creation time.
"""

from __future__ import annotations

import json
import sys
import urllib.error
import urllib.request
from pathlib import Path

BASE = "https://www.paradigm.xyz/puzzles/api/v1"
UA = "semipack-research/0.1 (python-urllib)"


def accepted_entries() -> set[tuple[float, str]]:
    """Avoid guessing authorship from a strategy title shared by many submissions."""
    receipts = Path(__file__).parent / "submissions"
    entries = set()
    for path in receipts.glob("submission_*.json"):
        record = json.loads(path.read_text())
        if record.get("score") is not None and record.get("server_created_at"):
            entries.add((record["score"], record["server_created_at"]))
    return entries


def annotate(entries: list[dict]) -> None:
    accepted = accepted_entries()
    for row in entries:
        row["ours"] = (row["score"], row["created_at"]) in accepted


def main() -> None:
    out = Path(sys.argv[1] if len(sys.argv) > 1 else "experiments/leaderboard_snapshot.json")
    request = urllib.request.Request(BASE + "/packing/leaderboard", method="GET")
    request.add_header("User-Agent", UA)
    request.add_header("Accept", "application/json")
    try:
        with urllib.request.urlopen(request, timeout=60) as response:
            body = json.loads(response.read().decode("utf-8", errors="replace"))
    except urllib.error.HTTPError as exc:
        raise SystemExit(f"leaderboard request failed with HTTP {exc.code}") from exc
    entries = []
    for row in body.get("entries", []):
        sub = row.get("submission") if isinstance(row.get("submission"), dict) else {}
        entries.append(
            {
                "rank": row.get("rank"),
                "score": row.get("score"),
                "attempts": row.get("attempts"),
                "created_at": sub.get("createdAt"),
            }
        )
    annotate(entries)
    snapshot = {
        "read_utc": __import__("time").strftime("%Y-%m-%dT%H:%M:%SZ", __import__("time").gmtime()),
        "endpoint": BASE + "/packing/leaderboard",
        "total": body.get("total"),
        "entries": entries,
    }
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(snapshot, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"total": snapshot["total"], "entries": len(entries), "out": str(out)}))


if __name__ == "__main__":
    main()
