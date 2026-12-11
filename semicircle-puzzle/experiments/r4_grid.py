#!/usr/bin/env python3
"""Run the paired Round 4 annealing comparison."""

from __future__ import annotations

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

THREAD_ENV = {
    name: "1" for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS")
}
os.environ.update(THREAD_ENV)

from semipack.audit import audit_file
from semipack.geometry import PairTable
from semipack.io import read_candidate, sha256_file, write_candidate
from semipack.lattice import OfficialAreaCache, anneal_official, to_grid
from semipack.model import N_SHAPES
from semipack.official import score_file

ROOT = Path(__file__).resolve().parents[1]
SOURCE = Path("experiments/runs/r3_anneal_ours/candidate.json")
SCORER_COMMIT = "78a78626f098cd236f3a09bb2cb242f72951599d"
HYPOTHESIS = "Contact-pair lattice translations beat ordinary grid annealing under the same cap."
AREA_CAP = 0.996e-6
SEED = 402
SECONDS = 120.0


def write_report(path: Path, report: dict) -> None:
    path.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def prepare(run_id: str, coordinated: bool) -> tuple[Path, dict]:
    out = Path("experiments/runs") / run_id
    out.mkdir()
    config = {
        "max_seconds": SECONDS,
        "seed": SEED,
        "area_tol": AREA_CAP,
        "penalty": 100.0,
        "t_start": 2e-7,
        "t_end": 1e-9,
        "steps": (1, 2),
        "coordinated": coordinated,
    }
    source_paths = (Path("experiments/r4_grid.py"), Path("src/semipack/lattice.py"))
    manifest = {
        "run_id": run_id,
        "created_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "hypothesis": HYPOTHESIS,
        "method": "contact-pair annealing" if coordinated else "single-shape annealing",
        "expected_observation": "The coordinated variant gives a lower pinned score in 120 s.",
        "command": shlex.join([sys.executable, *sys.argv]),
        "source": str(SOURCE),
        "source_sha256": sha256_file(SOURCE),
        "scorer_commit": SCORER_COMMIT,
        "solver_files_sha256": {str(path): sha256_file(path) for path in source_paths},
        "config": config,
        "config_sha256": hashlib.sha256(json.dumps(config, sort_keys=True).encode()).hexdigest(),
        "environment": THREAD_ENV,
        "machine": platform.machine(),
        "cpu_affinity": sorted(os.sched_getaffinity(0)),
        "search_processes": 1,
    }
    write_report(out / "manifest.json", manifest)
    return out, manifest


def run(out: Path, manifest: dict) -> None:
    incumbents = out / "incumbents"
    incumbents.mkdir()
    pairs = PairTable.upper(N_SHAPES)
    start_score = score_file(SOURCE).score
    best_score: float | None = None
    checkpoints = 0

    def checkpoint(placements: list[dict[str, float]]) -> None:
        nonlocal best_score, checkpoints
        path = incumbents / f"{checkpoints:04d}.json"
        checkpoints += 1
        sha = write_candidate(path, placements)
        exact = read_candidate(path)
        score = score_file(path)
        max_area = float(OfficialAreaCache(to_grid(exact), pairs).areas.max())
        entry = {
            "file": str(path), "sha256": sha, "score": score.score,
            "valid": score.valid, "max_official_area": max_area, "mec": score.mec,
        }
        with (out / "incumbents.jsonl").open("a", encoding="utf-8") as log:
            log.write(json.dumps(entry, allow_nan=False) + "\n")
        if (
            score.valid
            and score.score is not None
            and max_area <= AREA_CAP
            and (best_score is None or score.score < best_score)
        ):
            best_score = score.score
            shutil.copyfile(path, out / "candidate.json")

    start_wall = time.perf_counter()
    start_cpu = time.process_time()
    fallback, info = anneal_official(read_candidate(SOURCE), **manifest["config"], on_incumbent=checkpoint)
    info.update(wall_s=time.perf_counter() - start_wall, cpu_s=time.process_time() - start_cpu)
    write_report(out / "search.json", info)
    candidate = out / "candidate.json"
    if best_score is None:
        write_candidate(candidate, fallback)

    cli = Path(sys.executable).with_name("semipack")
    result = subprocess.run([cli, "validate", candidate], capture_output=True, text=True, check=False)
    (out / "validation.json").write_text(result.stdout, encoding="utf-8")
    (out / "validation.stderr").write_text(result.stderr, encoding="utf-8")
    validation = json.loads(result.stdout)
    audit = audit_file(candidate)
    write_report(out / "audit.json", audit)
    report = {
        "run_id": manifest["run_id"],
        "official": validation,
        "source_official_radius": start_score,
        "strict_shape_status": audit["strict_shape_status"],
        "candidate_sha256": sha256_file(candidate),
        "within_cap": best_score is not None,
        "max_official_area": float(OfficialAreaCache(to_grid(read_candidate(candidate)), pairs).areas.max()),
        "checkpoints": checkpoints,
        "run_status": (
            "invalid" if best_score is None else "keep" if best_score < start_score else "discard"
        ),
        "search_wall_s": info["wall_s"],
        "search_cpu_s": info["cpu_s"],
    }
    if result.returncode not in (0, 1) or audit["official"] != validation:
        raise RuntimeError(f"Inconsistent validation for {candidate}")
    write_report(out / "result.json", report)
    print(json.dumps(report, indent=2), flush=True)


def main() -> None:
    os.chdir(ROOT)
    runs = [prepare("r4c_ordinary", False), prepare("r4c_coordinated", True)]
    for out, manifest in runs:
        run(out, manifest)


if __name__ == "__main__":
    main()
