#!/usr/bin/env python
"""Round 7 Arm A: constrained strict polish and six-decimal phase repair."""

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
from pathlib import Path

import numpy as np
from _ledger import SCORER_COMMIT, now_utc, solver_digest
from scipy.optimize import minimize

from semipack.audit import audit_file
from semipack.fast import kernel_name, pair_clearance_c
from semipack.geometry import PairTable, containment, min_enclosing_circle, pair_clearance
from semipack.io import read_candidate, sha256_file, to_placements, write_candidate
from semipack.lattice import refine_strict
from semipack.model import N_SHAPES, pack, unpack
from semipack.official import score_file

N = N_SHAPES
PAIRS = PairTable.upper(N)
SOURCE = Path("experiments/runs/r4a_pool_diverse/state_00006.json")
STRICT_REFERENCE = 2.9486915500841335
SEED = 701
BUDGET = 300.0
MARGINS = (2e-6, 1e-6, 5e-7, 2e-7, 1e-7, 0.0)
PHASES = 12000
TOP_PHASES = 8
THREAD_ENV = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS")


def write_json(path: Path, value: object) -> None:
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def constraints(x: np.ndarray, margin: float) -> tuple[np.ndarray, np.ndarray]:
    """Positive slacks and gradients, with both diameter endpoints explicit."""
    p, angles, radius = unpack(x)
    sd, ux, uy, dti, dtj = pair_clearance_c(p, angles)
    con = containment(p, angles, np.zeros(2), grad=True)
    k = np.arange(PAIRS.count)
    j = np.arange(N)
    jac = np.zeros((PAIRS.count + 3 * N, 3 * N + 1))
    jac[k, PAIRS.i] = -ux
    jac[k, PAIRS.j] = ux
    jac[k, PAIRS.i + N] = -uy
    jac[k, PAIRS.j + N] = uy
    jac[k, PAIRS.i + 2 * N] = dti
    jac[k, PAIRS.j + 2 * N] = dtj
    rows = PAIRS.count + j
    jac[rows, j] = -con.gx
    jac[rows, j + N] = -con.gy
    jac[rows, j + 2 * N] = -con.gt
    jac[PAIRS.count:, -1] = 1.0
    normals = np.column_stack([np.cos(angles), np.sin(angles)])
    tangent = np.column_stack([-normals[:, 1], normals[:, 0]])
    values = [sd - margin, radius - con.rho]
    for block, sign in enumerate((1, -1), start=1):
        endpoint = p + sign * tangent
        length = np.linalg.norm(endpoint, axis=1)
        unit = endpoint / np.maximum(length, 1e-15)[:, None]
        rows = PAIRS.count + block * N + j
        jac[rows, j] = -unit[:, 0]
        jac[rows, j + N] = -unit[:, 1]
        jac[rows, j + 2 * N] = sign * (unit * normals).sum(axis=1)
        values.append(radius - length)
    return np.concatenate(values), jac


def polish(x: np.ndarray, margin: float, deadline: float):
    """SLSQP with an analytical Jacobian and a shared search deadline."""
    grad = np.zeros_like(x)
    grad[-1] = 1.0
    previous = None
    cached = None

    def evaluate(trial: np.ndarray):
        nonlocal previous, cached
        if time.perf_counter() >= deadline:
            raise TimeoutError("Continuous optimization reached deadline")
        if previous is None or not np.array_equal(previous, trial):
            previous = trial.copy()
            cached = constraints(trial, margin)
        return cached

    return minimize(
        lambda trial: trial[-1],
        x,
        jac=lambda trial: grad,
        constraints=[{
            "type": "ineq",
            "fun": lambda trial: evaluate(trial)[0],
            "jac": lambda trial: evaluate(trial)[1],
        }],
        method="SLSQP",
        options={"maxiter": 250, "ftol": 1e-12},
    )


def grid_phases(
    state: np.ndarray, rng: np.random.Generator, deadline: float
) -> tuple[list[tuple[float, int, np.ndarray]], dict]:
    """Find strict rounded packings by changing the rigid pose before rounding."""
    p, theta, _ = unpack(state)
    phases = rng.random((PHASES, 3))
    phases[0] = 0.0
    top: list[tuple[float, int, np.ndarray]] = []
    feasible = 0
    tested = 0
    for index, phase in enumerate(phases):
        if time.perf_counter() >= deadline:
            break
        rotation = phase[0] * 2 * np.pi
        c, s = np.cos(rotation), np.sin(rotation)
        shift = (phase[1:] - 0.5) * 1e-6
        pts = np.round(p @ np.array([[c, s], [-s, c]]) + shift, 6)
        angles = np.round(theta + rotation, 6)
        tested += 1
        if pair_clearance_c(pts, angles)[0].min() < 1e-10:
            continue
        feasible += 1
        bound = float(containment(pts, angles, shift).max())
        if len(top) < TOP_PHASES or bound < top[-1][0]:
            top.append((bound, index, pack(pts, angles, bound)))
            top.sort(key=lambda row: row[0])
            top = top[:TOP_PHASES]
    return top, {"tested": tested, "strict_feasible": feasible}


def validate_checkpoint(path: Path) -> dict:
    """Run the CLI and independent numerical audit on the exact saved file."""
    proc = subprocess.run(
        [str(Path(sys.executable).with_name("semipack")), "validate", str(path)],
        check=True, capture_output=True, text=True,
    )
    score = json.loads(proc.stdout)
    score["candidate_sha256"] = sha256_file(path)
    audit = audit_file(path)
    assert score["score"] == audit["official"]["score"]
    assert audit["exact"]["strict_nonoverlap"]
    write_json(path.with_suffix(".validation.json"), score)
    write_json(path.with_suffix(".audit.json"), audit)
    return audit


def run(out: Path) -> None:
    out.mkdir(parents=True, exist_ok=False)
    config = {
        "seed": SEED, "margins": MARGINS, "slsqp_maxiter": 250, "slsqp_ftol": 1e-12,
        "phases_per_margin": PHASES, "top_phases": TOP_PHASES,
        "min_screening_clearance": 1e-10, "lattice_max_sweeps": 30,
        "reference_radius": STRICT_REFERENCE,
    }
    script_sha = sha256_file(Path(__file__))
    manifest = {
        "run_id": out.name,
        "created_utc": now_utc(),
        "hypothesis": "Seed-44 contact structure improves the strict round-4 incumbent.",
        "method": "Constrained polish, rigid-pose grid repair and strict lattice descent",
        "source": str(SOURCE),
        "source_sha256": sha256_file(SOURCE),
        "provenance": "Rank 6 from independent random pool seed 44, no public coordinates.",
        "script_sha256": script_sha,
        "solver_revision": f"uncommitted:{script_sha[:12]}",
        "solver_sha256": solver_digest(),
        "scorer_commit": SCORER_COMMIT,
        "config": config,
        "config_sha256": hashlib.sha256(json.dumps(config, sort_keys=True).encode()).hexdigest(),
        "budget": {"wall_s": BUDGET, "processes": 1, "threads": 1},
        "platform": platform.platform(),
        "cpu_count": os.cpu_count(),
        "command": " ".join(
            [*(f"{key}=1" for key in THREAD_ENV), shlex.join([sys.executable, *sys.argv])]
        ),
    }
    write_json(out / "manifest.json", manifest)
    if kernel_name() != "c":
        raise RuntimeError("Compiled geometry kernel required")

    rng = np.random.default_rng(SEED)
    state = np.array(json.loads(SOURCE.read_text()), dtype=float)
    incumbents = []
    stages = []
    best_score = float("inf")
    best_path = None
    trial_path = out / "trial.json"
    wall_start, cpu_start = time.perf_counter(), time.process_time()
    deadline = wall_start + BUDGET

    def consider(placements: list[dict[str, float]], stage: str):
        nonlocal best_path, best_score
        if time.perf_counter() >= deadline:
            return
        write_candidate(trial_path, placements)
        rows = read_candidate(trial_path)
        p = np.array([[row["x"], row["y"]] for row in rows])
        theta = np.array([row["theta"] for row in rows])
        clearance = float(pair_clearance(p, theta, PAIRS).min())
        if clearance < 0:
            return
        official = score_file(trial_path)
        if not official.valid or official.score is None:
            trial_path.replace(out / f"invalid_{stage}.json")
            return
        if official.score < best_score:
            best_score = official.score
            best_path = out / f"checkpoint_{len(incumbents):03d}.json"
            shutil.copyfile(trial_path, best_path)
            record = {
                "stage": stage, "path": best_path.name, "score": best_score,
                "sha256": sha256_file(best_path), "clearance": clearance,
                "mec": list(official.mec), "elapsed_s": time.perf_counter() - wall_start,
            }
            incumbents.append(record)
            write_json(out / "incumbents.json", incumbents)
            print(json.dumps(record), flush=True)

    status = "completed"
    for stage, margin in enumerate(MARGINS):
        if time.perf_counter() >= deadline:
            status = "timeout"
            break
        try:
            result = polish(state, margin, deadline)
        except TimeoutError:
            status = "timeout"
            break
        candidate_state = result.x
        slack, _ = constraints(candidate_state, margin)
        p, theta, _ = unpack(candidate_state)
        center_x, center_y, radius = min_enclosing_circle(p, theta)
        candidate_state = pack(p - [center_x, center_y], theta, radius)
        write_json(out / f"continuous_{stage}.json", candidate_state.tolist())
        info = {
            "margin": margin, "optimizer_success": bool(result.success),
            "optimizer_message": str(result.message), "iterations": int(result.nit),
            "constraint_min": float(slack.min()), "continuous_radius": float(radius),
            "continuous_clearance": float(pair_clearance(p, theta, PAIRS).min()),
        }
        if slack.min() >= -1e-8:
            state = candidate_state
            phases, grid_info = grid_phases(state, rng, deadline)
            info.update(grid_info)
            for _, index, trial in phases:
                consider(to_placements(trial), f"{stage}_phase_{index}")
            if phases and best_path is not None and time.perf_counter() < deadline - 6:
                refined, lattice_info = refine_strict(
                    read_candidate(best_path), max_sweeps=30, seed=SEED,
                )
                info["lattice"] = lattice_info
                consider(refined, f"{stage}_lattice")
        stages.append(info)
        write_json(out / "stages.json", stages)
        print(json.dumps(info), flush=True)

    search_wall, search_cpu = time.perf_counter() - wall_start, time.process_time() - cpu_start
    trial_path.unlink(missing_ok=True)
    wall_verify, cpu_verify = time.perf_counter(), time.process_time()
    best_audit = None
    if best_path:
        for record in incumbents:
            validate_checkpoint(out / record["path"])
        final_path = out / "candidate.json"
        shutil.copyfile(best_path, final_path)
        best_audit = validate_checkpoint(final_path)
        assert best_audit["official"]["score"] == best_score

    summary = {
        "status": status,
        "stages": stages,
        "search_wall_s": search_wall,
        "search_cpu_s": search_cpu,
        "validation_wall_s": time.perf_counter() - wall_verify,
        "validation_cpu_s": time.process_time() - cpu_verify,
        "candidate_sha256": sha256_file(final_path) if best_path else None,
        "official": best_audit["official"] if best_audit else None,
        "strict_shape_status": best_audit["strict_shape_status"] if best_audit else None,
        "min_pair_clearance": best_audit["exact"]["min_pair_clearance"] if best_audit else None,
        "improvement": STRICT_REFERENCE - best_score if best_path else None,
        "incumbent_count": len(incumbents),
        "config_sha256": manifest["config_sha256"],
    }
    write_json(out / "result.json", summary)
    print(json.dumps(summary), flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-id", default="r7a_strict")
    args = parser.parse_args()
    if any(os.environ.get(key) != "1" for key in THREAD_ENV):
        parser.error("Set each numerical thread environment variable to 1.")
    run(Path("experiments/runs") / args.run_id)


if __name__ == "__main__":
    main()
