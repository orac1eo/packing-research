#!/usr/bin/env python
"""Submit the round-1 candidates: strict first, then official after the cooldown.

The API key is read from the environment by :mod:`semipack.submit`; nothing
secret is printed or saved.  A candidate is only submitted when the server's
own validation endpoint accepts it.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from semipack import submit
from semipack.io import read_candidate

CANDIDATES = {
    "strict": ROOT / "solutions" / "round1_strict.json",
    "official": ROOT / "solutions" / "round1_official.json",
    "round2": ROOT / "solutions" / "round2_official.json",
}
STRATEGY_NAME = "basin hopping"
RECORDS = ROOT / "experiments" / "submissions"


def wait_for_cooldown(tag: str) -> None:
    """Block until the server reports that a submission is allowed."""
    while True:
        state = submit.cooldown()
        body = state["body"] if isinstance(state["body"], dict) else {}
        if state["status"] == 200 and body.get("canSubmit") is True:
            return
        print(f"{tag}: cooldown active (next {body.get('nextSubmissionAt', 'unknown')}); waiting 30 s", flush=True)
        time.sleep(30)


def main() -> None:
    which = sys.argv[1] if len(sys.argv) > 1 else "both"
    for tag, path in CANDIDATES.items():
        if which not in ("both", tag):
            continue
        if not path.exists():
            print(f"{tag}: {path} is missing; skipped", flush=True)
            continue
        wait_for_cooldown(tag)
        check = submit.validate(read_candidate(path))
        print(f"{tag}: server validation {json.dumps(check)}", flush=True)
        body = check["body"] if isinstance(check["body"], dict) else {}
        if check["status"] != 200 or body.get("valid") is not True:
            print(f"{tag}: server validation did not accept the candidate; not submitting", flush=True)
            continue
        record = submit.submit_candidate(path, STRATEGY_NAME, RECORDS)
        print(
            json.dumps(
                {
                    "candidate": tag,
                    "sha256": record["candidate_sha256"],
                    "http_status": record["http_status"],
                    "submission_id": record["submission_id"],
                    "score": record["score"],
                    "events": [e["event"] for e in record["events"]],
                }
            ),
            flush=True,
        )


if __name__ == "__main__":
    main()
