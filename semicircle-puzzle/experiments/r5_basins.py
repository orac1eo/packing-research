#!/usr/bin/env python3
"""Compare two independent pool basins at the same official-area target."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import shlex
import shutil
import signal
import subprocess
import sys
import time
import traceback
from pathlib import Path
from typing import Any

THREAD_ENV = {
    key: "1" for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS")
}
os.environ.update(THREAD_ENV)

import numpy as np
from _ledger import SCORER_COMMIT, now_utc, solver_digest
from check_isomorphism import graph, isomorphic

from semipack.audit import audit_file
from semipack.geometry import PairTable, pair_clearance
from semipack.io import (
    read_candidate,
    sha256_file,
    state_from_placements,
    to_placements,
    write_candidate,
)
from semipack.lattice import (
    OfficialAreaCache,
    anneal_official,
    refine_official,
    repair_official,
    to_grid,
)
from semipack.model import N_SHAPES, unpack
from semipack.official import score_file
from semipack.tolerance import tolerance_polish

ROOT = Path(__file__).resolve().parents[1]
RUNS = Path("experiments/runs")
THIS_FILE = Path("experiments/r5_basins.py")
TARGET = 0.985e-6
CAP = 0.996e-6
HYPOTHESIS = "The independent rank-6 graph reaches a lower official radius than the rank-0 graph."
Placement = list[dict[str, float]]


def write_json(path: Path, data: Any) -> None:
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")


class Checkpoints:
    def __init__(self, out: Path, source: Path, pairs: PairTable) -> None:
        self.out = out
        self.pairs = pairs
        self.entries: dict[str, dict[str, Any]] = {}
        (out / "checkpoints").mkdir()
        start = out / "warm_start.json"
        shutil.copyfile(source, start)
        self.record(start, "warm_start")

    def record(self, path: Path, stage: str) -> None:
        digest = sha256_file(path)
        if digest in self.entries:
            self.entries[digest]["stages"].append(stage)
            if path != self.out / "warm_start.json":
                path.unlink()
            return
        score = score_file(path)
        area = float(OfficialAreaCache(to_grid(read_candidate(path)), self.pairs).areas.max())
        within_cap = bool(score.valid and area <= CAP)
        self.entries[digest] = {
            "path": str(path), "stages": [stage], "sha256": digest, "valid": score.valid,
            "score": score.score, "mec": score.mec, "errors": score.errors,
            "max_official_area": area, "within_cap": within_cap,
        }
        write_json(self.out / "checkpoints.json", list(self.entries.values()))

    def save(self, placements: Placement, stage: str) -> None:
        path = self.out / "checkpoints" / f"{len(self.entries):03d}_{stage}.json"
        pending = path.with_suffix(".tmp")
        write_candidate(pending, placements)
        pending.replace(path)
        self.record(path, stage)


def continuation(
    source: Path, checkpoints: Checkpoints, config: dict[str, Any], info: dict[str, Any], log: Any
) -> None:
    pairs = checkpoints.pairs
    state = state_from_placements(read_candidate(source))
    positions, angles, _ = unpack(state)
    clearance = pair_clearance(positions, angles, pairs)
    margins = np.where(clearance < 0.0, clearance, 5e-6)
    polish = tolerance_polish(
        state, pairs, target=TARGET, rounds=config["rounds"], verify=True, log=log, margins=margins,
        area_budget=CAP,
        on_incumbent=lambda candidate: checkpoints.save(candidate, "polish_incumbent"),
    )
    write_json(checkpoints.out / "last_state.json", polish.state.tolist())
    info["polish"] = {"valid_within_cap": polish.placements is not None, "last_radius": polish.radius}
    if polish.placements is not None:
        checkpoints.save(polish.placements, "polish_best")
    rounded = to_placements(polish.state)
    checkpoints.save(rounded, "polish_last")
    repaired, info["repair"] = repair_official(
        rounded, max_sweeps=config["repair_sweeps"], seed=config["seed"], pairs=pairs, area_tol=CAP,
    )
    checkpoints.save(repaired, "repair")
    refined, hard_info = refine_official(
        repaired, max_sweeps=config["refine_sweeps"], seed=config["seed"], pairs=pairs, area_tol=CAP,
    )
    info["hard_refine"] = hard_info
    checkpoints.save(refined, "hard_refine")
    if hard_info["max_official_area"] > CAP:
        refined, info["soft_refine"] = refine_official(
            repaired, max_sweeps=config["refine_sweeps"], seed=config["seed"], pairs=pairs, area_tol=CAP,
            penalty=config["refine_penalty"],
        )
        checkpoints.save(refined, "soft_refine")


def comparison(path: Path, original: Path) -> list[dict[str, Any]]:
    controls = {
        "round4_pool_source": original,
        "round1_independent": Path("solutions/round1_strict.json"),
        "published_rorz": Path("solutions/published_rorz.json"),
    }
    comparisons = []
    for tolerance in (1e-4, 1e-3, 2e-3):
        adjacency, kinds = graph(path, tolerance)
        record = {"tolerance": tolerance, "edges": sum(kinds.values()), "kinds": kinds, "controls": {}}
        for name, control in controls.items():
            other, _ = graph(control, tolerance)
            plain = [["edge" if edge else None for edge in row] for row in adjacency]
            other_plain = [["edge" if edge else None for edge in row] for row in other]
            record["controls"][name] = {
                "file": str(control), "labelled": isomorphic(adjacency, other) is not None,
                "unlabelled": isomorphic(plain, other_plain) is not None,
            }
        comparisons.append(record)
    return comparisons


def verify(path: Path, artifact: Path) -> dict[str, Any]:
    result = subprocess.run(
        [Path(sys.executable).with_name("semipack"), "validate", path], capture_output=True, text=True,
        check=False,
    )
    artifact.with_suffix(".validation.json").write_text(result.stdout, encoding="utf-8")
    artifact.with_suffix(".validation.stderr").write_text(result.stderr, encoding="utf-8")
    audit = audit_file(path)
    write_json(artifact.with_suffix(".audit.json"), audit)
    validation = json.loads(result.stdout)
    if audit["official"] != validation or result.returncode != (0 if validation["valid"] else 1):
        raise RuntimeError(f"Inconsistent CLI and audit results for {path}")
    return audit


def deadline(_signal: int, _frame: Any) -> None:
    raise TimeoutError("Search reached its wall-clock deadline")


def run(
    out: Path, source: Path, original: Path, config: dict[str, Any], rank: int, *, defer_audit: bool = False,
) -> Path:
    out.mkdir()
    polish = config["method"] == "continuation"
    solver = solver_digest()
    script = sha256_file(THIS_FILE)
    manifest = {
        "run_id": out.name, "created_utc": now_utc(), "hypothesis": HYPOTHESIS,
        "method": config["method"], "rank": rank, "source": str(source),
        "source_sha256": sha256_file(source), "pool_source": str(original),
        "pool_source_sha256": sha256_file(original),
        "solver_revision": f"6539e11+{script[:12]}", "solver_sha256": solver,
        "script_sha256": script, "scorer_commit": SCORER_COMMIT, "config": config,
        "config_sha256": hashlib.sha256(json.dumps(config, sort_keys=True).encode()).hexdigest(),
        "command": shlex.join([sys.executable, *sys.argv]), "environment": THREAD_ENV,
        "machine": platform.machine(), "cpu_affinity": sorted(os.sched_getaffinity(0)),
        "expected_observation": "At matched budgets and seeds, rank 6 beats rank 0 under the cap.",
        "search_processes": 1,
    }
    write_json(out / "manifest.json", manifest)
    checkpoints = Checkpoints(out, source, PairTable.upper(N_SHAPES))
    search: dict[str, Any] = {"status": "completed"}
    with (out / "run.log").open("w", encoding="utf-8") as log_file:
        def log(message: str) -> None:
            print(message, file=log_file, flush=True)

        previous = signal.signal(signal.SIGALRM, deadline)
        wall, cpu = time.perf_counter(), time.process_time()
        signal.setitimer(signal.ITIMER_REAL, config["budget_s"])
        try:
            if polish:
                continuation(source, checkpoints, config, search, log)
            else:
                result, search["anneal"] = anneal_official(
                    read_candidate(source), max_seconds=config["budget_s"] - 0.25, seed=config["seed"],
                    area_tol=CAP, penalty=config["penalty"], t_start=config["t_start"], t_end=config["t_end"],
                    steps=tuple(config["steps"]), pairs=checkpoints.pairs,
                    on_incumbent=lambda candidate: checkpoints.save(candidate, "anneal_incumbent"),
                )
                checkpoints.save(result, "anneal_best")
        except TimeoutError as error:
            search["status"] = "timeout"
            log(str(error))
        except Exception:  # noqa: BLE001 - preserve the best checkpoint and report the crash
            search["status"] = "crash"
            log(traceback.format_exc())
        finally:
            signal.setitimer(signal.ITIMER_REAL, 0)
            signal.signal(signal.SIGALRM, previous)
            search.update(wall_s=time.perf_counter() - wall, cpu_s=time.process_time() - cpu)

    write_json(out / "search.json", search)
    recorded = {Path(entry["path"]) for entry in checkpoints.entries.values()}
    for path in sorted((out / "checkpoints").glob("*.json")):
        if path not in recorded:
            checkpoints.record(path, "deadline_checkpoint")
    write_json(out / "checkpoints.json", list(checkpoints.entries.values()))
    if defer_audit:
        return out / "candidate.json"
    return finish(out, original, config, rank, list(checkpoints.entries.values()), search)


def finish(
    out: Path, original: Path, config: dict[str, Any], rank: int,
    entries: list[dict[str, Any]], search: dict[str, Any],
) -> Path:
    start = entries[0]
    chosen = min(
        entries,
        key=lambda entry: (
            not entry["within_cap"], not entry["valid"],
            entry["score"] if entry["score"] is not None else float("inf"),
        ),
    )
    candidate = out / "candidate.json"
    shutil.copyfile(chosen["path"], candidate)
    if sha256_file(candidate) != chosen["sha256"]:
        raise RuntimeError(f"Checkpoint hash changed for {candidate}")
    audit_wall, audit_cpu = time.perf_counter(), time.process_time()
    for entry in entries:
        path = Path(entry["path"])
        if sha256_file(path) != entry["sha256"]:
            raise RuntimeError(f"Checkpoint hash changed for {path}")
        verify(path, path.with_suffix(""))
    audit = verify(candidate, candidate.with_suffix(""))
    write_json(out / "contact_comparison.json", comparison(candidate, original))
    write_json(out / "checkpoints.json", entries)
    better = bool(chosen["valid"] and (not start["valid"] or chosen["score"] < start["score"]))
    status = search["status"]
    if status == "completed":
        status = "invalid" if not chosen["valid"] else "keep" if better else "discard"
    report = {
        "run_id": out.name, "rank": rank, "seed": config["seed"], "status": status,
        "official": audit["official"], "strict_shape_status": audit["strict_shape_status"],
        "candidate_sha256": chosen["sha256"], "source_official_radius": start["score"],
        "max_official_area": chosen["max_official_area"], "within_cap": chosen["within_cap"],
        "chosen_stages": chosen["stages"], "checkpoint_count": len(entries),
        "search_wall_s": search["wall_s"], "search_cpu_s": search["cpu_s"],
        "validation_wall_s": time.perf_counter() - audit_wall,
        "validation_cpu_s": time.process_time() - audit_cpu,
    }
    write_json(out / "result.json", report)
    print(json.dumps(report), flush=True)
    return candidate


def read_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def anneal_config(budget: float, seed: int) -> dict[str, Any]:
    return {
        "method": "grid annealing", "budget_s": budget, "seed": seed, "area_tol": CAP,
        "penalty": 100.0, "t_start": 2e-7, "t_end": 1e-9, "steps": (1, 2),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rank", type=int, choices=(0, 6), required=True)
    parser.add_argument("--prefix", default="r5a")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--finish-timeout", action="store_true")
    mode.add_argument("--finish-run", choices=("polish", "s501", "s502"))
    mode.add_argument("--anneal-seed", type=int, choices=(501, 502))
    parser.add_argument("--polish-seconds", type=float, default=180.0)
    parser.add_argument("--anneal-seconds", type=float, default=120.0)
    args = parser.parse_args()
    os.chdir(ROOT)
    source = RUNS / "r4a_pool_diverse" / f"candidate_{args.rank:05d}.json"
    prefix = RUNS / f"{args.prefix}_rank{args.rank}"
    polish_out = prefix.with_name(f"{prefix.name}_polish")
    if args.finish_timeout or args.finish_run:
        stage = args.finish_run or "polish"
        out = prefix.with_name(f"{prefix.name}_{stage}")
        manifest = read_json(out / "manifest.json")
        entries = read_json(out / "checkpoints.json")
        search = read_json(out / "search.json")
        if (out / "result.json").exists() or (args.finish_timeout and search["status"] != "timeout"):
            raise ValueError("Only a recorded search with pending final verification can be finished")
        finish(out, source, manifest["config"], args.rank, entries, search)
        return
    if args.anneal_seed is not None:
        config = anneal_config(args.anneal_seconds, args.anneal_seed)
        out = prefix.with_name(f"{prefix.name}_s{args.anneal_seed}")
        run(out, polish_out / "candidate.json", source, config, args.rank, defer_audit=True)
        return
    config = {
        "method": "continuation", "budget_s": args.polish_seconds, "seed": 0, "rounds": 60, "target": TARGET,
        "area_tol": CAP, "repair_sweeps": 60, "refine_sweeps": 300, "refine_penalty": 1e6,
    }
    polished = run(polish_out, source, source, config, args.rank)
    for seed in (501, 502):
        config = anneal_config(args.anneal_seconds, seed)
        run(prefix.with_name(f"{prefix.name}_s{seed}"), polished, source, config, args.rank)


if __name__ == "__main__":
    main()
