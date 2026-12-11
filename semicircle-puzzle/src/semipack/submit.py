"""Submission to the Paradigm Puzzles API.

The API key is read from the environment variable
`PARADIGM_PUZZLES_API_KEY` and is never written to a log or a record.  Only
an allow-list of response fields is kept, at any depth, so account identifiers
and any other private data returned by the endpoint are dropped before
anything is saved or printed.
"""

from __future__ import annotations

import json
import os
import time
import urllib.error
import urllib.request
from pathlib import Path

from .io import read_candidate, sha256_file

BASE_URL = "https://www.paradigm.xyz/puzzles/api/v1"
USER_AGENT = "semipack-research/0.1 (python-urllib)"
KEY_ENV = "PARADIGM_PUZZLES_API_KEY"
KEEP_FIELDS = frozenset(
    {
        "id", "score", "valid", "rank", "name", "createdAt", "status", "error", "message", "errors",
        "canSubmit", "nextSubmissionAt", "attempts",
    }
)


def _key() -> str:
    key = os.environ.get(KEY_ENV, "")
    if not key:
        raise RuntimeError(f"{KEY_ENV} is not set")
    return key


def redact(obj: object) -> object:
    """Keep only allow-listed fields of a decoded JSON value (top level)."""
    if isinstance(obj, dict):
        return {k: redact(v) for k, v in obj.items() if k in KEEP_FIELDS}
    if isinstance(obj, list):
        return [redact(v) for v in obj]
    if isinstance(obj, (int, float, str, bool)) or obj is None:
        return obj
    return str(obj)


def extract(obj: object, found: dict[str, object] | None = None) -> dict[str, object]:
    """Collect allow-listed scalar fields at any depth of a decoded value."""
    if found is None:
        found = {}
    if isinstance(obj, dict):
        for k, v in obj.items():
            if k in KEEP_FIELDS and not isinstance(v, (dict, list)):
                found.setdefault(k, v)
            else:
                extract(v, found)
    elif isinstance(obj, list):
        for v in obj:
            extract(v, found)
    return found


def _request(
    method: str, path: str, payload: dict[str, object] | None = None, timeout: float = 120.0, attempts: int = 3
):
    """Perform an authenticated request and return (status, decoded body).

    Read requests are retried after a transient network failure.  A write
    request is not retried blindly, because it may already have been accepted.
    """
    data = json.dumps(payload).encode("utf-8") if payload is not None else None
    body = ""
    status = 0
    for attempt in range(attempts):
        request = urllib.request.Request(BASE_URL + path, data=data, method=method)
        request.add_header("Authorization", f"Bearer {_key()}")
        request.add_header("Content-Type", "application/json")
        # The default Python-urllib agent is rejected with 403 by the API's edge.
        request.add_header("User-Agent", USER_AGENT)
        try:
            with urllib.request.urlopen(request, timeout=timeout) as response:
                body = response.read().decode("utf-8", errors="replace")
                status = response.status
            break
        except urllib.error.HTTPError as exc:
            body = exc.read().decode("utf-8", errors="replace")
            status = exc.code
            break
        except (urllib.error.URLError, TimeoutError, ConnectionError):
            if attempt + 1 == attempts or method != "GET":
                raise
            time.sleep(2.0 * (attempt + 1))
    try:
        return status, json.loads(body)
    except json.JSONDecodeError:
        return status, body


def _events(body: object) -> list[dict[str, object]]:
    """Parse a Server-Sent Events stream into events with allow-listed fields."""
    events: list[dict[str, object]] = []
    if not isinstance(body, str):
        return events
    for block in body.split("\n\n"):
        name = "message"
        data_lines = []
        for line in block.splitlines():
            if line.startswith("event:"):
                name = line[6:].strip()
            elif line.startswith("data:"):
                data_lines.append(line[5:].strip())
        if not data_lines:
            continue
        raw = "\n".join(data_lines)
        try:
            data: object = json.loads(raw)
        except json.JSONDecodeError:
            data = {"message": raw[:200]}
        events.append({"event": name, "fields": extract(data)})
    return events


def cooldown() -> dict[str, object]:
    """Current cooldown state for the packing challenge (redacted)."""
    status, body = _request("GET", "/packing/cooldown")
    return {"status": status, "body": redact(body)}


def validate(placements: list[dict[str, float]]) -> dict[str, object]:
    """Score coordinates with the server without submitting them (redacted)."""
    status, body = _request("POST", "/packing/validate", {"semicircles": placements})
    return {"status": status, "body": redact(body)}


def latest_submission(name: str) -> dict[str, object]:
    """Newest submission carrying the given strategy name (allow-listed fields)."""
    status, body = _request("GET", "/packing/submissions")
    items = body if isinstance(body, list) else body.get("submissions", []) if isinstance(body, dict) else []
    for item in items:
        fields = extract(item)
        if fields.get("name") == name:
            return fields
    return {"status": status}


def submit_candidate(path: str | Path, name: str, record_dir: str | Path) -> dict[str, object]:
    """Submit a candidate file under the given strategy name and save a record."""
    placements = read_candidate(path)
    payload = {"name": name, "semicircles": placements}
    digest = sha256_file(path)
    try:
        status, body = _request("POST", "/packing/run-stream", payload, timeout=300.0)
    except (urllib.error.URLError, TimeoutError, ConnectionError):
        # The request may have been accepted before the connection failed.
        found = latest_submission(name)
        if "id" not in found:
            raise
        status, body = 0, {}
    events = _events(body)
    result = next((e["fields"] for e in reversed(events) if "id" in e["fields"] or "score" in e["fields"]), None)
    if result is None and isinstance(body, dict):  # a plain JSON reply instead of a stream
        result = extract(body)
    if result is None or "id" not in result:  # the stream carried no identifier: ask the server
        result = latest_submission(name)
    record = {
        "submitted_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "endpoint": BASE_URL + "/packing/run-stream",
        "request": {"name": name, "semicircles": placements, "authorization": "Bearer [redacted]"},
        "candidate_file": str(path),
        "candidate_sha256": digest,
        "http_status": status,
        "events": events,
        "submission_id": result.get("id") if result else None,
        "score": result.get("score") if result else None,
        "server_created_at": result.get("createdAt") if result else None,
    }
    out = Path(record_dir)
    out.mkdir(parents=True, exist_ok=True)
    stamp = time.strftime("%Y%m%dT%H%M%SZ", time.gmtime())
    (out / f"submission_{stamp}_{digest[:12]}.json").write_text(
        json.dumps(record, indent=2) + "\n", encoding="utf-8"
    )
    return record


def backfill_record(path: str | Path, name: str) -> dict[str, object]:
    """Fill a record with the submission identifier and score reported by the server."""
    record_path = Path(path)
    record = json.loads(record_path.read_text(encoding="utf-8"))
    found = latest_submission(name)
    record["submission_id"] = found.get("id")
    record["score"] = found.get("score")
    record["server_created_at"] = found.get("createdAt")
    record["events"] = []
    record_path.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    return record
