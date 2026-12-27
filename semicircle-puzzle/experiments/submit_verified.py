"""Submit the best independently verified improvement accepted by server validation."""

from __future__ import annotations

import json
import math
import os
import time
from pathlib import Path

from semipack import submit
from semipack.io import read_candidate, sha256_file
from semipack.official import score_file

RECORDS = Path("experiments/submissions")
# Only these original competition runs are eligible. The public control is excluded.
RUNS = (
    "r40c_s4002",
    "r15b_s1501",
    "r15b_s1502",
    "r15b_s1503",
    "r15c_s1511",
    "r15c_s1512",
    "r15c_s1513",
    "r14a_m2_s1401",
    "r14a_m2_s1402",
    "r14a_m3_s1401",
    "r14a_m3_s1402",
    "r14b_near_s1411",
    "r14b_near_s1412",
    "r14b_wide_s1411",
    "r14b_wide_s1412",
    "r14c_s1421",
    "r14c_s1422",
    "r12c_tight_s1211",
    "r12c_tight_s1212",
    "r12c_wide_s1211",
    "r12c_wide_s1212",
    "r11b_block",
    "r11c_block",
    "r9b_angles",
    "r9a_angles",
    "r9c_angles",
    "r8b_joint",
    "r7c_contacts",
)


def eligible(records: Path, runs: tuple[str, ...]) -> list[tuple[float, Path, str]]:
    known = [json.loads(p.read_text()) for p in records.glob("submission_*.json")]
    seen = {row["candidate_sha256"] for row in known}
    best = min((row["score"] for row in known if row.get("score") is not None), default=math.inf)
    queue = []
    for name in runs:
        directory = Path("experiments/runs") / name
        path = directory / "candidate.json"
        result = json.loads((directory / "result.json").read_text())
        digest = sha256_file(path)
        if digest != result["candidate_sha256"]:
            raise ValueError(f"Candidate hash mismatch for {name}")
        if digest in seen or result["run_status"] != "keep":
            continue
        audit = json.loads((directory / "audit.json").read_text())
        cli = json.loads((directory / "validation.json").read_text())
        if not cli["valid"] or cli != result["official"] or audit["official"] != cli:
            raise ValueError(f"Unverified result for {name}")
        if cli["score"] < best:
            queue.append((float(cli["score"]), path, digest))
            seen.add(digest)
    return sorted(queue)


def main():
    queue = eligible(RECORDS, RUNS)
    if not queue:
        print("No unsubmitted improvement.")
        return
    if not os.environ.get(submit.KEY_ENV):
        raise SystemExit(
            f"{submit.KEY_ENV} is unavailable. No request sent. {len(queue)} candidates queued."
        )
    for score, path, digest in queue:
        local = score_file(path)
        if not local.valid or local.score != score or sha256_file(path) != digest:
            raise RuntimeError("Candidate failed repeat verification")
        response = submit.validate(read_candidate(path))
        body = response["body"]
        if response["status"] not in (200, 400, 422) or not isinstance(body, dict):
            raise SystemExit(f"Validation unavailable, HTTP {response['status']}. No write sent.")
        if body.get("valid") is False:
            print(f"Server rejected {path.parent.name} during validation.")
            continue
        if response["status"] != 200 or body.get("valid") is not True:
            raise SystemExit("Unrecognized validation response. No write sent.")
        if not isinstance(body.get("score"), (float, int)):
            raise SystemExit("No server score. No write sent.")
        if body["score"] >= min(
            float(row["score"])
            for row in (json.loads(p.read_text()) for p in RECORDS.glob("submission_*.json"))
            if row.get("score") is not None
        ):
            continue
        while True:
            check = submit.cooldown()
            info = check["body"]
            if (
                check["status"] != 200
                or not isinstance(info, dict)
                or type(info.get("canSubmit")) is not bool
            ):
                raise SystemExit("Cooldown state unavailable. No write sent.")
            if info["canSubmit"]:
                break
            time.sleep(30)
        if sha256_file(path) != digest or (score, path, digest) not in eligible(RECORDS, RUNS):
            raise SystemExit("Candidate is no longer eligible.")
        receipt = submit.submit_candidate(path, f"Joint rounding {digest[:10]}", RECORDS)
        print(
            json.dumps(
                {
                    key: receipt[key]
                    for key in ("candidate_sha256", "http_status", "submission_id", "score")
                }
            )
        )
        if not receipt["submission_id"] or receipt["score"] is None:
            raise SystemExit("Submission status uncertain. Reconcile before retrying.")
        return
    print("No server-validated improvement.")


if __name__ == "__main__":
    main()
