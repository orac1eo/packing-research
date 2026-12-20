"""Freeze independent predictions, then compare them to public validation verdicts."""

from __future__ import annotations

import argparse
import json
import math
import time
from dataclasses import asdict
from pathlib import Path

from _ledger import SCORER_COMMIT, now_utc
from r5_area import THREAD_ENV, write_report

# isort: split
from semipack.compatibility import compare_file, remote_verdict
from semipack.io import read_candidate, sha256_file, write_candidate
from semipack.official import load_solution

OUT = Path("experiments/runs/r12a_holdout")
ARCHIVE = Path("experiments/runs")
CONTROLS = [
    *(
        ARCHIVE / f"r9{letter}_angles/incumbents/{i:04d}.json"
        for letter, n in [("a", 3), ("b", 2)]
        for i in range(n)
    ),
    *(ARCHIVE / f"r8b_joint/incumbents/{i:04d}.json" for i in [0, 3, 6]),
    Path("solutions/round4_official.json"),
    Path("solutions/round7_official.json"),
    Path("solutions/round11_strict.json"),
    Path("vendor/official/solution.json"),
]
SOURCE = Path("solutions/round9_accepted.json")
TURNS = [-3, -2, -1, 1, 2, 3]


def freeze():
    OUT.mkdir()
    write_report(
        OUT / "manifest.json",
        {
            "created_utc": now_utc(),
            "budget_s": 480,
            "hypothesis": "Wrapping all serialized angles to signed principal values and rounding reproduces server pairs and scores.",
            "method": "Predictions frozen before remote validation. Six whole-turn controls from the accepted independent C pose.",
            "seed": "deterministic",
            "environment": THREAD_ENV,
            "scorer_commit": SCORER_COMMIT,
            "files": {
                str(p): sha256_file(p)
                for p in [*CONTROLS, SOURCE, Path(__file__), Path("src/semipack/compatibility.py")]
            },
            "turns": TURNS,
            "command": [
                ".venv/bin/python experiments/r12_holdout.py freeze",
                ".venv/bin/python experiments/r12_holdout.py check",
            ],
        },
    )
    wall, cpu = time.perf_counter(), time.process_time()
    all_paths = list(CONTROLS)
    for turns in TURNS:
        sample = read_candidate(SOURCE)
        for row in sample:
            row["theta"] += math.tau * turns
        path = OUT / f"control_{turns:+d}.json"
        write_candidate(path, sample)
        all_paths.append(path)
    data = [{"path": str(path), **compare_file(path)} for path in all_paths]
    write_report(
        OUT / "predictions.json",
        {"rows": data, "wall_s": time.perf_counter() - wall, "cpu_s": time.process_time() - cpu},
    )
    print("Frozen cases", len(data), sha256_file(OUT / "predictions.json"))


def check():
    wall, cpu = time.perf_counter(), time.process_time()
    path = OUT / "predictions.json"
    frozen = json.loads(path.read_text())
    log = OUT / "checks.jsonl"
    checked = [json.loads(s) for s in log.read_text().splitlines()] if log.exists() else []
    if not checked:
        write_report(
            OUT / "before_requests.json",
            {"utc": now_utc(), "predictions_sha256": sha256_file(path)},
        )
    assert (
        sha256_file(path)
        == json.loads((OUT / "before_requests.json").read_text())["predictions_sha256"]
    )
    for row in frozen["rows"][len(checked) :]:
        assert sha256_file(row["path"]) == row["candidate_sha256"]
        value = remote_verdict(load_solution(row["path"]))
        rec = {"sha256": row["candidate_sha256"], "utc": now_utc(), "server": asdict(value)}
        with log.open("a") as fh:
            fh.write(json.dumps(rec) + "\n")
        checked.append(rec)
        print(len(checked), row["path"], value.valid, value.score, value.pairs, flush=True)
        time.sleep(1.0)
    metrics = {}
    for field in ["pinned", "predicted"]:
        errors = {"verdict": 0, "pairs": 0, "score": 0}
        for row, actual in zip(frozen["rows"], checked, strict=True):
            assert actual["sha256"] == row["candidate_sha256"]
            observed = actual["server"]
            guess = row[field]
            errors["verdict"] += int(observed["valid"] != guess["valid"])
            errors["pairs"] += len(
                set(map(tuple, observed["pairs"])) ^ set(map(tuple, guess["pairs"]))
            )
            if observed["valid"] and guess["valid"]:
                errors["score"] += int(abs(observed["score"] - guess["score"]) > 1e-10)
        metrics[field] = errors
    result = {
        "cases": len(checked),
        "errors": metrics,
        "online_wall_s": time.perf_counter() - wall,
        "online_cpu_s": time.process_time() - cpu,
    }
    write_report(OUT / "result.json", result)
    print(result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["freeze", "check"])
    if parser.parse_args().mode == "freeze":
        freeze()
    else:
        check()
