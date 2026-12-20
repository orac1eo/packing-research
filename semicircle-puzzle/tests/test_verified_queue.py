"""Check provenance, duplicate suppression, and checkpoint integrity offline."""

import json
from importlib import import_module
from pathlib import Path

import pytest

from semipack.io import sha256_file


def test_only_verified_distinct_improvements_are_queued(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "experiments"))
    runner = import_module("submit_verified")
    monkeypatch.chdir(tmp_path)
    receipts = tmp_path / "receipts"
    receipts.mkdir()
    (receipts / "submission_1.json").write_text(
        json.dumps({"score": 3.0, "candidate_sha256": "prior"})
    )
    for i, (score, tag) in enumerate([(2.96, "one"), (2.95, "two"), (2.96, "one"), (3.2, "worse")]):
        run = tmp_path / "experiments" / "runs" / str(i)
        run.mkdir(parents=True)
        candidate = run / "candidate.json"
        candidate.write_text(tag)
        valid = {"score": score, "valid": True}
        audit = {"official": valid}
        (run / "validation.json").write_text(json.dumps(valid))
        (run / "audit.json").write_text(json.dumps(audit))
        (run / "result.json").write_text(
            json.dumps(audit | {"candidate_sha256": sha256_file(candidate), "run_status": "keep"})
        )
    runs = ("0", "1", "2", "3")
    queue = runner.eligible(receipts, runs)
    assert [row[0] for row in queue] == [2.95, 2.96]
    (receipts / "submission_2.json").write_text(
        json.dumps({"score": None, "candidate_sha256": queue[0][2]})
    )
    assert [row[0] for row in runner.eligible(receipts, runs)] == [2.96]
    queue[1][1].write_text("changed")
    with pytest.raises(ValueError, match="hash mismatch"):
        runner.eligible(receipts, runs)
