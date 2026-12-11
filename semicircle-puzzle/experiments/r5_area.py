#!/usr/bin/env python3
"""Round 5 pilot of direct polygon-area sequential linear programming."""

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
import warnings
from collections import Counter
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import TextIO

THREAD_ENV = {
    name: "1"
    for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS")
}
os.environ.update(THREAD_ENV)

import numpy as np
import scipy
import shapely
from scipy.optimize import OptimizeWarning, linprog
from scipy.stats.qmc import Halton
from semicircle_packing.geometry import Semicircle, semicircle_polygon
from shapely.geometry import Polygon

from semipack.audit import audit_file
from semipack.geometry import PairTable, containment, min_enclosing_circle, pair_clearance
from semipack.io import sha256_file, write_candidate
from semipack.official import load_solution, score_file

ROOT = Path(__file__).resolve().parents[1]
SOURCE = Path("experiments/runs/r4_submission_repair/candidate.json")
RUN_ID = "r5c_area_slp"
SCORER_COMMIT = "78a78626f098cd236f3a09bb2cb242f72951599d"
HYPOTHESIS = "Direct polygon-area linearization improves on penalty-based grid search."
CONFIG = {
    "seed": None,
    "search_budget_s": 300.0,
    "continuous_budget_s": 100.0,
    "targets": (0.996e-6, 0.995e-6, 0.993e-6, 0.991e-6, 0.987e-6, 0.983e-6),
    "rounded_area_cap": 0.996e-6,
    "fd_step": 0.2e-6,
    "step_unit": 1e-6,
    "area_unit": 1e-8,
    "initial_trust": 4e-6,
    "min_trust": 2e-9,
    "max_trust": 16e-6,
    "max_iterations_per_target": 45,
    "area_constraint_buffer": 2e-13,
    "continuous_feasibility_tol": 2e-13,
    "merit_area_weight": 300.0,
    "min_merit_gain": 1e-12,
    "model_radius_screening_slack": 1e-8,
    "model_area_screening_slack": 1e-9,
    "projection_rotation_half_width_rad": 5e-3,
    "projection_translation_half_width": 0.5e-6,
    "projection_batch": 128,
    "projection_search": "Unshifted rounding, then unscrambled three-dimensional Halton phases",
    "highs_method": "highs-ds",
    "highs_threads": 1,
    "highs_primal_feasibility_tolerance": 1e-9,
}


@dataclass
class State:
    placements: np.ndarray  # row order x, y, theta
    center: np.ndarray
    radius: float


@dataclass
class AreaModel:
    areas: np.ndarray
    gradient: np.ndarray  # pair by shape by x, y, theta
    pairs: PairTable


def write_report(path: Path, report: dict) -> None:
    path.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def record(log: TextIO, event: dict) -> None:
    log.write(json.dumps(event, allow_nan=False) + "\n")
    log.flush()


def polygon(row: np.ndarray) -> Polygon:
    return semicircle_polygon(Semicircle(*map(float, row)))


def exact_areas(placements: np.ndarray, pairs: PairTable) -> np.ndarray:
    """Measure each potentially intersecting pair in scorer index order."""
    polygons = [polygon(row) for row in placements]
    delta = placements[pairs.i, :2] - placements[pairs.j, :2]
    areas = np.zeros(pairs.count)
    for k in np.flatnonzero(np.hypot(delta[:, 0], delta[:, 1]) <= 2.0):
        areas[k] = polygons[pairs.i[k]].intersection(polygons[pairs.j[k]]).area
    return areas


def area_model(placements: np.ndarray, pairs: PairTable, trust: float) -> AreaModel:
    """Central differences of official polygon areas in the current trust box."""
    h = CONFIG["fd_step"]
    clearance = pair_clearance(placements[:, :2], placements[:, 2], pairs)
    # Each shape moves by at most (sqrt(2) + 1)*trust in Hausdorff distance.
    near = clearance <= 5.0 * trust + 2.0 * h
    active = PairTable(pairs.i[near], pairs.j[near])
    polygons = [polygon(row) for row in placements]
    areas = np.array(
        [polygons[i].intersection(polygons[j]).area for i, j in zip(*active, strict=True)]
    )
    gradient = np.zeros((active.count, len(placements), 3))
    for i, row in enumerate(placements):
        left = np.flatnonzero(active.i == i)
        right = np.flatnonzero(active.j == i)
        if left.size + right.size == 0:
            continue
        for axis in range(3):
            offset = np.zeros(3)
            offset[axis] = h
            plus, minus = polygon(row + offset), polygon(row - offset)
            for k in left:
                other = polygons[active.j[k]]
                gradient[k, i, axis] = (
                    plus.intersection(other).area - minus.intersection(other).area
                ) / (2 * h)
            for k in right:
                other = polygons[active.i[k]]
                gradient[k, i, axis] = (
                    other.intersection(plus).area - other.intersection(minus).area
                ) / (2 * h)
    return AreaModel(areas, gradient, active)


def containment_model(state: State) -> tuple[np.ndarray, np.ndarray]:
    n = len(state.placements)
    fit = containment(state.placements[:, :2], state.placements[:, 2], state.center, grad=True)
    gradient = np.zeros((n, 3 * n + 3))
    axis = np.arange(n)
    gradient[axis, axis * 3] = fit.gx
    gradient[axis, axis * 3 + 1] = fit.gy
    gradient[axis, axis * 3 + 2] = fit.gt
    gradient[:, -3] = -fit.gx
    gradient[:, -2] = -fit.gy
    gradient[:, -1] = -1.0
    return fit.rho, gradient


def lp_step(
    state: State, model: AreaModel, target: float, trust: float, remaining: float
) -> tuple[np.ndarray | None, str]:
    unit, area_unit = CONFIG["step_unit"], CONFIG["area_unit"]
    n = len(state.placements)
    radius = np.zeros(3 * n + 3)
    radius[-1] = 1.0
    area_rows = np.zeros((model.pairs.count, 3 * n + 3))
    area_rows[:, : 3 * n] = model.gradient.reshape((model.pairs.count, 3 * n)) * unit / area_unit
    area_rhs = (target - CONFIG["area_constraint_buffer"] - model.areas) / area_unit
    rho, containment_rows = containment_model(state)
    # Fix one placement to remove the three rigid-motion degrees of freedom.
    bounds = [(0.0, 0.0)] * 3 + [(-trust / unit, trust / unit)] * (3 * n)
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore", message="Unrecognized options detected.*threads", category=OptimizeWarning
        )
        result = linprog(
            radius,
            A_ub=np.vstack((area_rows, containment_rows)),
            b_ub=np.concatenate((area_rhs, (state.radius - rho) / unit)),
            bounds=bounds,
            method=CONFIG["highs_method"],
            options={
                "threads": CONFIG["highs_threads"],
                "primal_feasibility_tolerance": CONFIG["highs_primal_feasibility_tolerance"],
                "time_limit": max(remaining, 1e-3),
            },
        )
    return (result.x * unit if result.success else None), str(result.message)


def polish(
    state: State, pairs: PairTable, target: float, deadline: float, log: TextIO, counts: Counter
) -> State:
    trust = CONFIG["initial_trust"]
    areas = exact_areas(state.placements, pairs)
    baseline_excess = float(np.maximum(areas - target, 0.0).sum())
    best = state if baseline_excess <= CONFIG["continuous_feasibility_tol"] else None
    for iteration in range(CONFIG["max_iterations_per_target"]):
        if time.perf_counter() >= deadline or trust < CONFIG["min_trust"]:
            break
        model = area_model(state.placements, pairs, trust)
        step, status = lp_step(state, model, target, trust, deadline - time.perf_counter())
        event = {
            "target": target,
            "iteration": iteration,
            "trust": trust,
            "active_pairs": model.pairs.count,
            "max_abs_area_derivative": float(np.abs(model.gradient).max(initial=0.0)),
            "lp_status": status,
        }
        if step is None:
            trust *= 0.5
            counts["lp_rejected"] += 1
            record(log, event | {"disposition": "lp_failure"})
            continue
        placement_step = step[:-3].reshape((-1, 3))
        placements = state.placements + placement_step
        center = state.center + step[-3:-1]
        areas = exact_areas(placements, pairs)
        radius = float(containment(placements[:, :2], placements[:, 2], center).max())
        excess = float(np.maximum(areas - target, 0.0).sum())
        weight = CONFIG["merit_area_weight"]
        merit_gain = state.radius - radius + weight * (baseline_excess - excess)
        model_error = (
            areas[
                np.searchsorted(
                    pairs.i * len(placements) + pairs.j,
                    model.pairs.i * len(placements) + model.pairs.j,
                )
            ]
            - model.areas
            - np.einsum("kij,ij->k", model.gradient, placement_step)
        )
        event |= {
            "radius": radius,
            "lp_radius": state.radius + float(step[-1]),
            "max_exact_area": float(areas.max()),
            "sum_area_excess": excess,
            "max_abs_area_model_error": float(np.abs(model_error).max(initial=0.0)),
            "merit_gain": merit_gain,
            "step": step.tolist(),
        }
        if merit_gain > CONFIG["min_merit_gain"]:
            predicted_gain = -step[-1] + weight * baseline_excess
            state = State(placements, center, radius)
            baseline_excess = excess
            counts["continuous_accepted"] += 1
            record(log, event | {"disposition": "accepted"})
            if excess <= CONFIG["continuous_feasibility_tol"] and (
                best is None or radius < best.radius
            ):
                best = state
            if merit_gain >= 0.75 * predicted_gain:
                trust = min(1.5 * trust, CONFIG["max_trust"])
        else:
            trust *= 0.5
            counts["continuous_rejected"] += 1
            record(log, event | {"disposition": "no_exact_merit_decrease"})
    return best or state


def rounded_phases(state: State, phases: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Rigidly transform, round, and map the quantization errors back to the base pose."""
    angle = (2 * phases[:, 2] - 1.0) * CONFIG["projection_rotation_half_width_rad"]
    shift = (2 * phases[:, :2] - 1.0) * CONFIG["projection_translation_half_width"]
    c, s = np.cos(angle), np.sin(angle)
    rotation = np.stack((c, -s, s, c), axis=1).reshape((-1, 2, 2))
    rows = np.empty((len(phases), *state.placements.shape))
    rows[:, :, :2] = state.placements[:, :2] @ rotation + shift[:, None, :]
    rows[:, :, 2] = state.placements[:, 2] - angle[:, None]
    rounded = np.round(rows, 6)
    error = rounded - rows
    error[:, :, :2] = error[:, :, :2] @ rotation.transpose((0, 2, 1))
    return rounded, error


def projected_radius_bound(state: State, errors: np.ndarray) -> np.ndarray:
    """Lower bound for the linearized containment objective after the center moves."""
    rho, gradient = containment_model(state)
    n = len(rho)
    # Convex combinations of three outward normals that balance at the current MEC.
    # Fall back to an uninformative bound if the active set is numerically degenerate.
    active = np.flatnonzero(rho >= state.radius - 1e-10)
    matrix = np.vstack((gradient[active, -3:-1].T, np.ones(len(active))))
    if len(active) != 3:
        return np.full(len(errors), -np.inf)
    try:
        weights = np.linalg.solve(matrix, np.array([0.0, 0.0, 1.0]))
    except np.linalg.LinAlgError:
        return np.full(len(errors), -np.inf)
    if np.any(weights < 0.0):
        return np.full(len(errors), -np.inf)
    bound = weights @ rho[active]
    weighted_gradient = weights @ gradient[active, : 3 * n]
    return bound + errors.reshape((len(errors), 3 * n)) @ weighted_gradient


def project(
    out: Path,
    states: list[State],
    pairs: PairTable,
    best: float,
    deadline: float,
    log: TextIO,
    counts: Counter,
) -> float:
    phases = Halton(d=3, scramble=False)
    models = [area_model(state.placements, pairs, CONFIG["initial_trust"]) for state in states]
    cap = CONFIG["rounded_area_cap"]
    first = np.full((1, 3), 0.5)
    offset = -1
    while time.perf_counter() < deadline:
        batch = first if offset == -1 else phases.random(CONFIG["projection_batch"])
        for start, (state, model) in enumerate(zip(states, models, strict=True)):
            rounded, errors = rounded_phases(state, batch)
            estimates = model.areas + np.einsum("kij,bij->bk", model.gradient, errors)
            eligible_area = estimates.max(axis=1) <= cap + CONFIG["model_area_screening_slack"]
            lower_bound = projected_radius_bound(state, errors)
            eligible_radius = lower_bound <= best + CONFIG["model_radius_screening_slack"]
            counts["rounded_proposed"] += len(batch)
            counts["rounded_screened_area"] += int((~eligible_area).sum())
            counts["rounded_screened_radius"] += int((eligible_area & ~eligible_radius).sum())
            for k in np.flatnonzero(eligible_area & eligible_radius):
                if time.perf_counter() >= deadline:
                    return best
                rows = rounded[k]
                areas = exact_areas(rows, pairs)
                max_area = float(areas.max())
                event = {"state": start, "phase_index": offset + int(k), "max_area": max_area}
                if max_area > cap:
                    counts["rounded_exact_area_rejected"] += 1
                    record(log, event | {"disposition": "exact_area_rejected"})
                    continue
                radius = min_enclosing_circle(rows[:, :2], rows[:, 2])[2]
                if radius >= best:
                    counts["rounded_exact_radius_rejected"] += 1
                    record(log, event | {"disposition": "exact_radius_rejected", "radius": radius})
                    continue
                path = out / "incumbents" / f"{counts['checkpoint']:04d}.json"
                placements = [
                    dict(zip(("x", "y", "theta"), map(float, row), strict=True)) for row in rows
                ]
                digest = write_candidate(path, placements)
                verified = score_file(path)
                counts["checkpoint"] += 1
                record(
                    log,
                    event
                    | {
                        "disposition": "checkpoint",
                        "score": verified.score,
                        "valid": verified.valid,
                        "mec": verified.mec,
                        "errors": verified.errors,
                        "file": str(path),
                        "sha256": digest,
                    },
                )
                if verified.valid and verified.score is not None and verified.score < best:
                    best = verified.score
                    shutil.copyfile(path, out / "candidate.json")
                    counts["rounded_improved"] += 1
        offset += len(batch)
    return best


def run(out: Path) -> dict:
    placements = np.array([(s.x, s.y, s.theta) for s in load_solution(SOURCE)])
    pairs = PairTable.upper(len(placements))
    source = score_file(SOURCE)
    if not source.valid or source.mec is None or source.score is None:
        raise ValueError("Round 5 arm C requires a valid starting file")
    shutil.copyfile(SOURCE, out / "candidate.json")
    (out / "incumbents").mkdir()
    shutil.copyfile(SOURCE, out / "incumbents" / "0000.json")
    counts = Counter(checkpoint=1)
    state = State(placements, np.array(source.mec[:2]), source.score)
    states = [state]
    start_wall, start_cpu = time.perf_counter(), time.process_time()
    continuous_deadline = start_wall + CONFIG["continuous_budget_s"]
    with (out / "continuous.jsonl").open("w", encoding="utf-8") as log:
        for target in CONFIG["targets"]:
            state = polish(state, pairs, target, continuous_deadline, log, counts)
            states.append(state)
            if time.perf_counter() >= continuous_deadline:
                break
    write_report(
        out / "continuous_states.json",
        {
            "states": [
                {
                    "center": s.center.tolist(),
                    "radius": s.radius,
                    "placements": s.placements.tolist(),
                    "max_area": float(exact_areas(s.placements, pairs).max()),
                }
                for s in states
            ],
            "wall_s": time.perf_counter() - start_wall,
            "cpu_s": time.process_time() - start_cpu,
        },
    )
    with (out / "projection.jsonl").open("w", encoding="utf-8") as log:
        record(
            log,
            {
                "disposition": "starting_file",
                "score": source.score,
                "mec": source.mec,
                "valid": source.valid,
                "file": str(out / "incumbents" / "0000.json"),
                "sha256": sha256_file(SOURCE),
            },
        )
        best = project(
            out, states, pairs, source.score, start_wall + CONFIG["search_budget_s"], log, counts
        )
    return {
        "source_official_radius": source.score,
        "best_official_radius": best,
        "search_wall_s": time.perf_counter() - start_wall,
        "search_cpu_s": time.process_time() - start_cpu,
        "counts": dict(counts),
    }


def main() -> None:
    os.chdir(ROOT)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-id", default=RUN_ID)
    args = parser.parse_args()
    out = Path("experiments/runs") / args.run_id
    out.mkdir()
    inputs = (
        Path(__file__).relative_to(ROOT),
        Path("src/semipack/geometry.py"),
        Path("src/semipack/official.py"),
        Path("uv.lock"),
    )
    write_report(
        out / "manifest.json",
        {
            "run_id": out.name,
            "created_utc": datetime.now(UTC).isoformat(timespec="seconds"),
            "hypothesis": HYPOTHESIS,
            "method": "Sequential LP with central area differences and deterministic lattice projection",
            "expected_observation": "Improve the accepted radius and outperform Round 5 grid annealing.",
            "command": shlex.join([sys.executable, *sys.argv]),
            "source": str(SOURCE),
            "source_sha256": sha256_file(SOURCE),
            "scorer_commit": SCORER_COMMIT,
            "solver_files_sha256": {str(path): sha256_file(path) for path in inputs},
            "config": CONFIG,
            "config_sha256": hashlib.sha256(
                json.dumps(CONFIG, sort_keys=True).encode()
            ).hexdigest(),
            "environment": THREAD_ENV,
            "machine": platform.machine(),
            "cpu_affinity": sorted(os.sched_getaffinity(0)),
            "versions": {
                "python": platform.python_version(),
                "numpy": np.__version__,
                "scipy": scipy.__version__,
                "shapely": shapely.__version__,
            },
            "search_processes": 1,
        },
    )
    try:
        report = run(out)
        write_report(out / "search.json", report)
        candidate = out / "candidate.json"
        cli = Path(sys.executable).with_name("semipack")
        result = subprocess.run(
            [cli, "validate", candidate], check=False, capture_output=True, text=True
        )
        (out / "validation.json").write_text(result.stdout, encoding="utf-8")
        (out / "validation.stderr").write_text(result.stderr, encoding="utf-8")
        result.check_returncode()
        validation = json.loads(result.stdout)
        audit = audit_file(candidate)
        write_report(out / "audit.json", audit)
        if audit["official"] != validation or report["best_official_radius"] != validation["score"]:
            raise RuntimeError("Inconsistent candidate validation")
        report |= {
            "official": validation,
            "strict_shape_status": audit["strict_shape_status"],
            "candidate_sha256": sha256_file(candidate),
            "max_official_area": max(
                (pair.get("area_official_polygon", 0.0) for pair in audit["pairs_below_1e-4"]),
                default=0.0,
            ),
            "run_status": (
                "keep" if validation["score"] < report["source_official_radius"] else "discard"
            ),
        }
        write_report(out / "result.json", report)
        print(json.dumps(report, indent=2), flush=True)
    except BaseException as exc:
        with (out / "errors.log").open("a", encoding="utf-8") as log:
            print(f"{type(exc).__name__}: {exc}", file=log)
        raise


if __name__ == "__main__":
    main()
