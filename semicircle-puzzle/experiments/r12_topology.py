#!/usr/bin/env python3
"""Round 12 B1: frustrate selected contacts, release, and search distinct basins."""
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
from pathlib import Path
from typing import Any

THREAD_ENV = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS")

import numpy as np
from _ledger import SCORER_COMMIT, now_utc, solver_digest
from check_isomorphism import graph, isomorphic
from r7_strict import polish

from semipack.audit import audit_file
from semipack.fast import kernel_name, pair_clearance_c, soft_relax_c
from semipack.geometry import PairTable, containment, min_enclosing_circle, pair_clearance
from semipack.io import (
    sha256_file,
    state_from_placements,
    to_placements,
    write_candidate,
)
from semipack.model import N_SHAPES, pack, unpack
from semipack.official import score_file
from semipack.relax import recenter

PAIRS = PairTable.upper(N_SHAPES)
ARCHIVE = Path("experiments/runs/r4a_pool_diverse")
INPUTS = (
    Path("solutions/round11_strict.json"), Path("solutions/round1_strict.json"),
    *(ARCHIVE / f"state_{rank:05d}.json" for rank in (0, 4, 6, 9)),
)
BUDGET = 480.0
REFERENCE = 2.9486813439337256
COMPETITIVE = 2.9495
SCREEN = 2.955
CONTACT_CUTOFF = 1e-3
MARGIN = 5e-7
PHASES = 384
HYPOTHESIS = "Temporary per-pair contact frustration and release reveal competitive strict topologies."


def write_json(path: Path, value: Any) -> None:
    pending = path.with_suffix(path.suffix + ".tmp")
    pending.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    pending.replace(path)


def clearances(state: np.ndarray) -> np.ndarray:
    points, angles, _ = unpack(state)
    return pair_clearance_c(points, angles)[0]


def fingerprint(state: np.ndarray, cutoff: float = 0.004) -> tuple[int, ...]:
    """Permutation-invariant graph colour refinement, used only for bank diversity."""
    active = clearances(state) <= cutoff
    adjacency = np.zeros((N_SHAPES, N_SHAPES), dtype=bool)
    adjacency[PAIRS.i[active], PAIRS.j[active]] = True
    adjacency |= adjacency.T
    colours = adjacency.sum(axis=1)
    for _ in range(3):
        signatures = [(int(colours[i]), *sorted(colours[adjacency[i]].tolist())) for i in range(N_SHAPES)]
        # Stable hashing keeps colours comparable between different graphs.
        colours = np.array([int.from_bytes(hashlib.sha256(str(s).encode()).digest()[:8], "little")
                            for s in signatures], dtype=np.uint64)
    return tuple(sorted(colours.tolist()))


def propose(state: np.ndarray, rng: np.random.Generator) -> tuple[np.ndarray, np.ndarray, dict]:
    """Stress one to three contacts at a shared shape, with positive or negative targets."""
    sd = clearances(state)
    potential = np.flatnonzero(sd < 0.025)
    anchor = int(rng.choice(potential))
    pivot = int(rng.choice([PAIRS.i[anchor], PAIRS.j[anchor]]))
    neighbours = potential[(PAIRS.i[potential] == pivot) | (PAIRS.j[potential] == pivot)]
    count = min(len(neighbours), int(rng.integers(1, 4)))
    chosen = rng.choice(neighbours, count, replace=False)
    amplitude = float(rng.uniform(0.06, 0.36))
    mode = str(rng.choice(["open", "yield", "mixed"]))
    margins = np.full(PAIRS.count, MARGIN)
    signs = np.ones(count)
    if mode == "yield":
        signs *= -1.0
    elif mode == "mixed":
        signs = rng.choice([-1.0, 1.0], count)
    margins[chosen] = amplitude * signs
    # The unmodified contacts remain strict; selected yielding edges admit overlap
    # temporarily. Nudge the pivot to avoid returning to exactly the old stationary point.
    points, angles, radius = unpack(state)
    points, angles = points.copy(), angles.copy()
    points[pivot] += rng.normal(0.0, amplitude / 4, 2)
    angles[pivot] += rng.normal(0.0, amplitude)
    return pack(points, angles, radius + 0.1), margins, {
        "mode": mode, "pivot": pivot, "edges": [[int(PAIRS.i[k]), int(PAIRS.j[k])] for k in chosen],
        "targets": margins[chosen].tolist(),
    }


def rounded_phases(state: np.ndarray, rng: np.random.Generator, deadline: float) -> tuple[np.ndarray | None, int]:
    points, angles, _ = unpack(state)
    best, best_bound = None, float("inf")
    feasible = 0
    for index in range(PHASES):
        if time.perf_counter() >= deadline:
            break
        phase = rng.random(3) if index else np.zeros(3)
        rotation = phase[0] * 2 * np.pi
        c, s = np.cos(rotation), np.sin(rotation)
        shift = (phase[1:] - 0.5) * 1e-6
        p = np.round(points @ np.array([[c, s], [-s, c]]) + shift, 6)
        a = np.round(angles + rotation, 6)
        if pair_clearance_c(p, a)[0].min() <= 1e-9:
            continue
        feasible += 1
        # The true optimized circle is computed for the best phase after screening.
        radius = float(containment(p, a, shift).max())
        if radius < best_bound:
            best, best_bound = pack(p, a, radius), radius
    return best, feasible


def verify(path: Path) -> dict:
    proc = subprocess.run([Path(sys.executable).with_name("semipack"), "validate", path],
                          check=True, capture_output=True, text=True)
    result = json.loads(proc.stdout)
    audit = audit_file(path)
    if result != audit["official"] or not audit["exact"]["strict_nonoverlap"]:
        raise RuntimeError(f"Verification failed for {path}")
    write_json(path.with_suffix(".validation.json"), result | {"candidate_sha256": sha256_file(path)})
    write_json(path.with_suffix(".audit.json"), audit)
    return audit


def deadline_handler(signum: int, frame: object) -> None:
    raise TimeoutError("Search budget exhausted")


def run(seed: int) -> None:
    out = Path("experiments/runs") / f"r12b1_s{seed}"
    out.mkdir(parents=True, exist_ok=False)
    cfg = {
        "seed": seed, "budget_s": BUDGET, "source_order": [str(p) for p in INPUTS],
        "competitive_radius": COMPETITIVE, "proxy_screen": SCREEN, "strict_reference": REFERENCE,
        "contact_cutoff": CONTACT_CUTOFF, "margin": MARGIN, "phase_trials": PHASES,
        "stress_schedule": [10, 100, 1000], "release_schedule": [10, 100, 1000],
        "stress_maxiter": 90, "release_maxiter": 150, "stress_amplitude": [0.06, 0.36],
        "modes": ["open", "yield", "mixed"], "bank_capacity": 12, "archive_restart_every": 3,
        "bank_radius_limit": 3.04, "bank_contact_cutoff": 0.004,
    }
    source_files = [Path(__file__), Path("experiments/r7_strict.py"), Path("experiments/check_isomorphism.py"),
                    *[Path("src/semipack") / f for f in ("geometry.py", "fast.py", "_kernel.c", "model.py",
                                                          "relax.py", "io.py", "audit.py", "official.py")]]
    script_hash = sha256_file(Path(__file__))
    manifest = {
        "run_id": out.name, "created_utc": now_utc(), "hypothesis": HYPOTHESIS,
        "method": "Contact-specific margin frustration, release and diversity-bank continuation",
        "command": " ".join([*(f"{key}=1" for key in THREAD_ENV), shlex.join([sys.executable, *sys.argv])]),
        "inputs": {str(path): sha256_file(path) for path in INPUTS},
        "provenance": "Round-1 seed 11, round-11 seed 44, random archive ranks 0/4/6/9 from seeds 43/44.",
        "scorer_commit": SCORER_COMMIT, "solver_revision": f"uncommitted:{script_hash[:12]}",
        "solver_sha256": solver_digest(), "source_sha256": {str(p): sha256_file(p) for p in source_files},
        "config": cfg, "config_sha256": hashlib.sha256(json.dumps(cfg, sort_keys=True).encode()).hexdigest(),
        "budget": {"wall_s": BUDGET, "processes": 1, "threads": 1}, "platform": platform.platform(),
        "cpu_count": os.cpu_count(),
    }
    write_json(out / "manifest.json", manifest)
    if kernel_name() != "c":
        raise RuntimeError("Compiled kernel required")
    rng = np.random.default_rng(seed)
    states = []
    for path in INPUTS:
        data = json.loads(path.read_text())
        states.append(state_from_placements(data) if isinstance(data[0], dict) else np.array(data, dtype=float))
    known = [graph(path, CONTACT_CUTOFF)[0] for path in INPUTS[:2]]
    bank = {fingerprint(state): (float(unpack(state)[2]), state, str(path)) for state, path in zip(states, INPUTS)}
    strict_reference = out / "start.json"
    shutil.copyfile(INPUTS[0], strict_reference)
    start_audit = verify(strict_reference)
    best_path, best_score = strict_reference, float(start_audit["official"]["score"])
    records: list[dict] = []
    continuous_best: dict[tuple[int, ...], float] = {}
    screened_keys: set[tuple[int, ...]] = set()
    iterations = evaluations = polished = competitive = attempted_phases = 0
    min_proxy = float("inf")
    min_continuous = float("inf")
    trial_file = out / "trial.json"
    wall_start, cpu_start = time.perf_counter(), time.process_time()
    deadline = wall_start + BUDGET - 1
    old_handler = signal.signal(signal.SIGALRM, deadline_handler)
    status = "completed"
    with (out / "trials.jsonl").open("w", buffering=1) as log:
        signal.setitimer(signal.ITIMER_REAL, BUDGET)
        try:
            while time.perf_counter() < deadline - 1:
                iterations += 1
                if iterations % 3 == 1:
                    idx = ((iterations - 1) // 3) % len(states)
                    parent, parent_name = states[idx], str(INPUTS[idx])
                else:
                    ranked = sorted(bank.values(), key=lambda row: row[0])
                    _, parent, parent_name = ranked[int(rng.integers(len(ranked)))]
                trial, margins, move = propose(parent, rng)
                forced, n1 = soft_relax_c(trial, (10, 100, 1000), 90, margins)
                trial, n2 = soft_relax_c(forced, (10, 100, 1000), 150, MARGIN)
                evaluations += n1 + n2
                trial = recenter(trial)
                p, a, proxy = unpack(trial)
                sd = pair_clearance_c(p, a)[0]
                min_proxy = min(min_proxy, float(proxy))
                key = fingerprint(trial)
                new_bank_graph = key not in bank
                if proxy < 3.04 and (new_bank_graph or proxy < bank[key][0] - 1e-7):
                    bank[key] = (float(proxy), trial.copy(), f"trial_{iterations}")
                    if len(bank) > 12:
                        del bank[max(bank, key=lambda k: bank[k][0])]
                info = {"trial": iterations, "parent": parent_name, **move, "proxy_radius": float(proxy),
                        "proxy_clearance": float(sd.min()), "new_bank_graph": new_bank_graph,
                        "target_edges_opened": int(np.sum(clearances(forced)[margins > 0.01] > 0.025)),
                        "elapsed_s": time.perf_counter() - wall_start}
                if proxy < SCREEN and (new_bank_graph or key not in screened_keys or iterations % 11 == 0):
                    screened_keys.add(key)
                    polished += 1
                    result = polish(trial, MARGIN, deadline)
                    state = recenter(result.x)
                    p, a, radius = unpack(state)
                    clearance = float(pair_clearance_c(p, a)[0].min())
                    min_continuous = min(min_continuous, float(radius) if clearance > 0 else float("inf"))
                    info.update(continuous_radius=float(radius), continuous_clearance=clearance,
                                slsqp_success=bool(result.success), slsqp_iterations=int(result.nit))
                    continuous_key = fingerprint(state, CONTACT_CUTOFF)
                    former = continuous_best.get(continuous_key, float("inf"))
                    if clearance > 0:
                        continuous_best[continuous_key] = min(former, float(radius))
                    if clearance > 0 and radius < COMPETITIVE and (radius < former - 1e-8 or radius < best_score):
                        attempted_phases += 1
                        rounded, feasible = rounded_phases(state, rng, deadline)
                        info["strict_phases"] = feasible
                        if rounded is not None:
                            write_candidate(trial_file, to_placements(rounded))
                            p, a, _ = unpack(rounded)
                            independent = float(pair_clearance(p, a, PAIRS).min())
                            if independent > 0:
                                candidate, kinds = graph(trial_file, CONTACT_CUTOFF)
                                novel = all(isomorphic(candidate, old) is None for old in known)
                                exact_radius = min_enclosing_circle(p, a)[2]
                                if novel or exact_radius < best_score + 1e-10:
                                    official = score_file(trial_file)
                                    info["official"] = official.score
                                    if official.valid and official.score <= COMPETITIVE:
                                        competitive += 1
                                        improved = official.score < best_score
                                        if novel or improved:
                                            path = out / f"checkpoint_{iterations:05d}.json"
                                            trial_file.replace(path)
                                            write_json(out / f"continuous_{iterations:05d}.json", state.tolist())
                                            record = {"path": path.name, "trial": iterations,
                                                      "score": official.score, "mec": list(official.mec),
                                                      "sha256": sha256_file(path), "kinds": kinds,
                                                      "novel_labelled_graph": novel, "improved": improved,
                                                      "strict_clearance": independent, "continuous_radius": float(radius)}
                                            records.append(record)
                                            write_json(out / "checkpoints.json", records)
                                            if novel:
                                                known.append(candidate)
                                            if improved:
                                                best_path, best_score = path, float(official.score)
                log.write(json.dumps(info, allow_nan=False) + "\n")
                if iterations % 20 == 0:
                    print(f"{seed} {iterations} trials, {polished} polishes, {best_score:.15f}, {time.perf_counter()-wall_start:.1f}s", flush=True)
        except TimeoutError:
            status = "budget exhausted"
        finally:
            signal.setitimer(signal.ITIMER_REAL, 0)
            signal.signal(signal.SIGALRM, old_handler)
    search_wall, search_cpu = time.perf_counter() - wall_start, time.process_time() - cpu_start
    trial_file.unlink(missing_ok=True)
    validate_wall, validate_cpu = time.perf_counter(), time.process_time()
    for entry in records:
        verify(out / entry["path"])
    final = out / "candidate.json"
    shutil.copyfile(best_path, final)
    audit = verify(final)
    if best_score != audit["official"]["score"]:
        raise RuntimeError("Final score changed")
    result = {"run_id": out.name, "seed": seed, "status": status, "search_wall_s": search_wall,
              "search_cpu_s": search_cpu, "iterations": iterations, "evaluations": evaluations,
              "polished": polished, "phase_attempts": attempted_phases, "competitive_official": competitive,
              "min_proxy_radius": min_proxy,
              "min_continuous_positive_clearance_radius": min_continuous if np.isfinite(min_continuous) else None,
              "novel_checkpoints": sum(record["novel_labelled_graph"] for record in records),
              "best_from": best_path.name, "official": audit["official"],
              "strict_shape_status": audit["strict_shape_status"], "candidate_sha256": sha256_file(final),
              "min_pair_clearance": audit["exact"]["min_pair_clearance"],
              "post_search_validation_wall_s": time.perf_counter() - validate_wall,
              "post_search_validation_cpu_s": time.process_time() - validate_cpu}
    write_json(out / "result.json", result)
    print(json.dumps(result), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", required=True, type=int, choices=(1201, 1202))
    args = parser.parse_args()
    if any(os.environ.get(key) != "1" for key in THREAD_ENV):
        parser.error("Set each numerical thread environment variable to 1 before launch")
    run(args.seed)
