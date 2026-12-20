"""Replay final phases from their saved seeds and compare all three verdicts."""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path
from tempfile import TemporaryDirectory

from _ledger import now_utc
from r12_search import BATCH, make_model, phase_batch, project

from semipack.compatibility import compare_file
from semipack.io import sha256_file, write_candidate


def replay(run: Path, model) -> dict:
    manifest = json.loads((run / "manifest.json").read_text())
    config = manifest["config"]
    saved = json.loads((run / "result.json").read_text())
    last = json.loads((run / "grid.jsonl").read_text().splitlines()[-1])
    phase = last["phase"]
    offset, index = divmod(phase, BATCH)
    sample = phase_batch(config["seed"], offset * BATCH, BATCH)[index : index + 1]
    hit, poses = project(model, sample, config["ceiling"])
    if hit.tolist() != [0]:
        raise ValueError(f"Unable to reproduce phase {phase}")
    records = [dict(zip(("x", "y", "theta"), map(float, row), strict=True)) for row in poses[0]]
    with TemporaryDirectory() as tmp:
        digest = write_candidate(Path(tmp) / "replay.json", records)
    if not (
        digest == saved["candidate_sha256"] == last["sha256"] == sha256_file(run / "candidate.json")
    ):
        raise ValueError(f"Phase {phase} did not reproduce the saved file")
    return {"phase": phase, "sha256": digest, "byte_identical": True}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", nargs="+", type=Path)
    parser.add_argument("--online", action="store_true", help="use public validation once per run")
    parser.add_argument("--save", action="store_true", help="record new checks in each run")
    args = parser.parse_args()
    model = make_model()
    for run in args.runs:
        output = run / ("server_validation.json" if args.online else "replay.json")
        if args.save and output.exists():
            raise FileExistsError(output)
        start, cpu = time.perf_counter(), time.process_time()
        result = replay(run, model)
        report = compare_file(run / "candidate.json", online=args.online)
        if report["changed_angles"] or not report["pinned"]["valid"]:
            raise ValueError(f"Invalid canonical phase in {run}")
        outcome = {
            "utc": now_utc(),
            "replay": result,
            **report,
            "wall_s": time.perf_counter() - start,
            "cpu_s": time.process_time() - cpu,
        }
        if args.save:
            output.write_text(json.dumps(outcome, indent=2) + "\n")
        print(run.name, result["phase"], report["pinned"], report["server"], flush=True)
        if args.online:
            time.sleep(1)


if __name__ == "__main__":
    main()
