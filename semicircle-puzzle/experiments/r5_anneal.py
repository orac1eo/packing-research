#!/usr/bin/env python3
"""Run one Round 5 ordinary lattice-annealing replicate."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import shlex
import shutil
import subprocess
import sys
import time
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

THREAD_ENV = dict.fromkeys(
    ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"), "1"
)
os.environ.update(THREAD_ENV)

from semipack.audit import audit_file
from semipack.geometry import PairTable
from semipack.io import read_candidate, sha256_file, write_candidate
from semipack.lattice import OfficialAreaCache, anneal_official, to_grid
from semipack.model import N_SHAPES
from semipack.official import score_file

ROOT = Path(__file__).resolve().parents[1]
SOURCE = Path("experiments/runs/r4_submission_repair/candidate.json")
SCORER_COMMIT = "78a78626f098cd236f3a09bb2cb242f72951599d"
HYPOTHESIS = "Multiple ordinary grid-annealing seeds improve the server-accepted incumbent."
AREA_CAP = 0.996e-6


def write_report(path: Path, report: dict[str, Any]) -> None:
    path.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def validate(path: Path, report_prefix: Path, pairs: PairTable) -> dict[str, Any]:
    command = [Path(sys.executable).with_name("semipack"), "validate", path]
    result = subprocess.run(command, capture_output=True, text=True, check=False)
    report_prefix.with_suffix(".stderr").write_text(result.stderr, encoding="utf-8")
    official = json.loads(result.stdout)
    write_report(report_prefix.with_suffix(".json"), official)
    audit = audit_file(path)
    write_report(report_prefix.with_name(report_prefix.stem + "_audit.json"), audit)
    if result.returncode != (0 if official["valid"] else 1) or audit["official"] != official:
        raise RuntimeError(f"Inconsistent validation for {path}")
    return {
        "file": str(path),
        "sha256": sha256_file(path),
        "official": official,
        "strict_shape_status": audit["strict_shape_status"],
        "max_official_area": float(OfficialAreaCache(to_grid(read_candidate(path)), pairs).areas.max()),
        "min_pair_clearance": audit["exact"]["min_pair_clearance"],
    }


def run(out: Path, manifest: dict[str, Any]) -> dict[str, Any]:
    start_score = score_file(SOURCE)
    if not start_score.valid or start_score.score is None:
        raise RuntimeError(f"Invalid input {SOURCE}")
    pairs = PairTable.upper(N_SHAPES)
    incumbents = out / "incumbents"
    incumbents.mkdir()
    checkpoints: list[Path] = []

    def checkpoint(placements: list[dict[str, float]]) -> None:
        path = incumbents / f"{len(checkpoints):04d}.json"
        write_candidate(path, placements)
        checkpoints.append(path)

    started = time.perf_counter()
    cpu_started = time.process_time()
    _, info = anneal_official(
        read_candidate(SOURCE), **manifest["config"], pairs=pairs, on_incumbent=checkpoint
    )
    info.update(wall_s=time.perf_counter() - started, cpu_s=time.process_time() - cpu_started)
    write_report(out / "search.json", info)

    best_path = SOURCE
    best_radius = start_score.score
    with (out / "incumbents.jsonl").open("w", encoding="utf-8") as log:
        for path in checkpoints:
            entry = validate(path, path.with_name(path.stem + "_validation"), pairs)
            log.write(json.dumps(entry, allow_nan=False) + "\n")
            official = entry["official"]
            if (
                official["valid"]
                and entry["max_official_area"] <= AREA_CAP
                and official["score"] < best_radius
            ):
                best_path = path
                best_radius = official["score"]

    candidate = out / "candidate.json"
    shutil.copyfile(best_path, candidate)
    final = validate(candidate, out / "validation", pairs)
    within_cap = final["max_official_area"] <= AREA_CAP
    status = "discard"
    if not final["official"]["valid"] or not within_cap:
        status = "invalid"
    elif best_radius < start_score.score:
        status = "keep"
    return {
        "run_id": manifest["run_id"],
        **final,
        "source_official_radius": start_score.score,
        "within_cap": within_cap,
        "checkpoints": len(checkpoints),
        "run_status": status,
        "search_wall_s": info["wall_s"],
        "search_cpu_s": info["cpu_s"],
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=int, choices=(503, 504, 505))
    args = parser.parse_args()
    os.chdir(ROOT)
    run_id = f"r5b_ordinary_s{args.seed}"
    out = Path("experiments/runs") / run_id
    out.mkdir()
    config = {
        "max_seconds": 120.0,
        "seed": args.seed,
        "area_tol": AREA_CAP,
        "penalty": 100.0,
        "t_start": 2e-7,
        "t_end": 1e-9,
        "steps": (1, 2),
        "coordinated": False,
    }
    files = (Path(__file__).resolve().relative_to(ROOT), Path("src/semipack/lattice.py"))
    manifest = {
        "run_id": run_id,
        "created_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "hypothesis": HYPOTHESIS,
        "method": "single-shape annealing",
        "expected_observation": "At least two seeds give a lower pinned score in 120 s each.",
        "source": str(SOURCE),
        "source_sha256": sha256_file(SOURCE),
        "command": shlex.join([sys.executable, *sys.argv]),
        "scorer_commit": SCORER_COMMIT,
        "solver_files_sha256": {str(path): sha256_file(path) for path in files},
        "config": config,
        "config_sha256": hashlib.sha256(json.dumps(config, sort_keys=True).encode()).hexdigest(),
        "environment": THREAD_ENV,
        "machine": platform.machine(),
        "cpu_affinity": sorted(os.sched_getaffinity(0)),
        "search_processes": 1,
    }
    write_report(out / "manifest.json", manifest)
    started = time.perf_counter()
    cpu_started = time.process_time()
    try:
        report = run(out, manifest)
    except Exception as error:
        write_report(out / "result.json", {
            "run_id": run_id,
            "run_status": "crash",
            "error": str(error),
            "wall_s": time.perf_counter() - started,
            "cpu_s": time.process_time() - cpu_started,
        })
        raise
    write_report(out / "result.json", report)
    print(json.dumps(report, indent=2), flush=True)


if __name__ == "__main__":
    main()
