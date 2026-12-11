#!/usr/bin/env python3
"""Endpoint-aware sequential LP with exact polygon-area rechecks."""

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
from datetime import UTC, datetime
from pathlib import Path
from typing import TextIO

# Load the shared one-thread environment before importing numerical libraries.
from r5_area import CONFIG as ROUND5_CONFIG
from r5_area import (
    ROOT,
    SCORER_COMMIT,
    SOURCE,
    THREAD_ENV,
    AreaModel,
    State,
    area_model,
    exact_areas,
    project,
    record,
    write_report,
)

# isort: split
import numpy as np
import scipy
import shapely
from scipy.optimize import OptimizeWarning, linprog

from semipack.audit import audit_file
from semipack.geometry import PairTable, containment
from semipack.io import sha256_file
from semipack.official import load_solution, score_file

CONFIG = ROUND5_CONFIG | {
    "search_budget_s": 420.0,
    "continuous_budget_s": 300.0,
    "round5_reference_radius": 2.948528837136022,
    "targets": (0.996e-6, 0.990e-6),
    "containment_rows": "Both diameter endpoints and arc extremum if reachable inside trust box",
    "jacobian_cache": "Reuse polygon-area derivatives after a rejected step at the same pose",
}


def containment_constraints(state: State, trust: float) -> tuple[np.ndarray, np.ndarray]:
    """Linearization rows for each endpoint and any reachable arc extremum."""
    theta = state.placements[:, 2]
    d = state.placements[:, :2] - state.center
    normal = np.column_stack((np.cos(theta), np.sin(theta)))
    tangent = np.column_stack((-normal[:, 1], normal[:, 0]))
    endpoints = np.stack((d + tangent, d - tangent), axis=1).reshape((-1, 2))
    endpoint_theta = np.stack((-normal, normal), axis=1).reshape((-1, 2))

    # The relative center displacement has norm <= 2*sqrt(2)*trust and
    # the unit normal changes by <= trust for a rotation bounded by trust.
    distance = np.linalg.norm(d, axis=1)
    support = np.einsum("ij,ij->i", d, normal)
    arc = np.flatnonzero(support >= -(distance + 2 * np.sqrt(2)) * trust)
    shape = np.concatenate((np.repeat(np.arange(len(d)), 2), arc))
    endpoint_count = len(endpoints)
    vectors = np.vstack((endpoints, d[arc]))
    norm = np.linalg.norm(vectors, axis=1)
    direction = np.divide(
        vectors, norm[:, None], out=np.zeros_like(vectors), where=norm[:, None] > 0
    )
    rho = norm.copy()
    rho[endpoint_count:] += 1.0

    jacobian = np.zeros((len(shape), 3 * len(d) + 3))
    row = np.arange(len(shape))
    jacobian[row, 3 * shape] = direction[:, 0]
    jacobian[row, 3 * shape + 1] = direction[:, 1]
    jacobian[row[:endpoint_count], 3 * shape[:endpoint_count] + 2] = np.einsum(
        "ij,ij->i", direction[:endpoint_count], endpoint_theta
    )
    jacobian[:, -3:-1] = -direction
    jacobian[:, -1] = -1.0
    return rho, jacobian


def lp_step(
    state: State,
    model: AreaModel,
    target: float,
    trust: float,
    remaining: float,
) -> tuple[np.ndarray | None, str, int]:
    unit, area_unit = CONFIG["step_unit"], CONFIG["area_unit"]
    n = len(state.placements)
    radius = np.zeros(3 * n + 3)
    radius[-1] = 1.0
    area_rows = np.pad(model.gradient.reshape((model.pairs.count, 3 * n)), ((0, 0), (0, 3)))
    area_rows *= unit / area_unit
    area_rhs = (target - CONFIG["area_constraint_buffer"] - model.areas) / area_unit
    rho, containment_rows = containment_constraints(state, trust)
    # Pin a single shape to fix the rigid-motion gauge.
    bounds = [(0.0, 0.0)] * 3 + [(-trust / unit, trust / unit)] * (3 * n)
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore", message="Unrecognized options detected.*threads", category=OptimizeWarning
        )
        fit = linprog(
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
    return (fit.x * unit if fit.success else None), str(fit.message), len(rho)


def polish(
    state: State,
    pairs: PairTable,
    target: float,
    deadline: float,
    log: TextIO,
    counts: Counter,
) -> State:
    trust = CONFIG["initial_trust"]
    weight = CONFIG["merit_area_weight"]
    areas = exact_areas(state.placements, pairs)
    excess = float(np.maximum(areas - target, 0.0).sum())
    best = state if excess <= CONFIG["continuous_feasibility_tol"] else None
    model = None
    for iteration in range(CONFIG["max_iterations_per_target"]):
        if time.perf_counter() >= deadline or trust < CONFIG["min_trust"]:
            break
        reused = model is not None
        if model is None:
            model = area_model(state.placements, pairs, CONFIG["max_trust"])
        counts["jacobian_reused" if reused else "jacobian_built"] += 1
        remaining = deadline - time.perf_counter()
        if remaining <= 0.0:
            break
        step, status, rows = lp_step(state, model, target, trust, remaining)
        event = {
            "target": target,
            "iteration": iteration,
            "trust": trust,
            "lp_status": status,
            "model_reused": reused,
            "area_rows": model.pairs.count,
            "containment_rows": rows,
        }
        if step is None:
            trust *= 0.5
            counts["lp_failed"] += 1
            record(log, event | {"disposition": "lp_failure"})
            continue
        displacement = step[:-3].reshape((-1, 3))
        placements = state.placements + displacement
        center = state.center + step[-3:-1]
        trial_areas = exact_areas(placements, pairs)
        farthest = containment(placements[:, :2], placements[:, 2], center)
        radius = float(farthest.max())
        trial_excess = float(np.maximum(trial_areas - target, 0.0).sum())
        merit_gain = state.radius - radius + weight * (excess - trial_excess)
        event |= {
            "lp_radius": state.radius + float(step[-1]),
            "exact_radius": radius,
            "controlling_shape": int(np.argmax(farthest)),
            "max_area": float(trial_areas.max()),
            "sum_area_excess": trial_excess,
            "merit_gain": merit_gain,
            "step": step.tolist(),
        }
        if merit_gain <= CONFIG["min_merit_gain"]:
            trust *= 0.5
            counts["continuous_rejected"] += 1
            record(log, event | {"disposition": "no_exact_merit_decrease"})
            continue
        predicted_gain = -float(step[-1]) + weight * excess
        if merit_gain >= 0.75 * predicted_gain:
            trust = min(trust * 1.5, CONFIG["max_trust"])
        state = State(placements, center, radius)
        excess = trial_excess
        if np.any(displacement):
            model = None
        counts["continuous_accepted"] += 1
        record(log, event | {"disposition": "accepted"})
        if excess <= CONFIG["continuous_feasibility_tol"] and (
            best is None or radius < best.radius
        ):
            best = state
    return best or state


def search(out: Path, source_file: Path) -> dict:
    placements = np.array([(s.x, s.y, s.theta) for s in load_solution(source_file)])
    pairs = PairTable.upper(len(placements))
    source = score_file(source_file)
    if not source.valid or source.mec is None or source.score is None:
        raise ValueError("Endpoint-aware linearization requires an officially valid starting file")
    (out / "incumbents").mkdir()
    shutil.copyfile(source_file, out / "candidate.json")
    shutil.copyfile(source_file, out / "incumbents" / "0000.json")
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
    projection_deadline = start_wall + CONFIG["search_budget_s"]
    projection_start_wall, projection_start_cpu = time.perf_counter(), time.process_time()
    with (out / "projection.jsonl").open("w", encoding="utf-8") as log:
        record(
            log,
            {
                "disposition": "starting_file",
                "score": source.score,
                "mec": source.mec,
                "valid": source.valid,
                "file": str(out / "incumbents" / "0000.json"),
                "sha256": sha256_file(source_file),
            },
        )
        best = project(out, states, pairs, source.score, projection_deadline, log, counts)
    return {
        "source_official_radius": source.score,
        "best_official_radius": best,
        "search_wall_s": time.perf_counter() - start_wall,
        "search_cpu_s": time.process_time() - start_cpu,
        "projection_wall_s": time.perf_counter() - projection_start_wall,
        "projection_cpu_s": time.process_time() - projection_start_cpu,
        "counts": dict(counts),
    }


def verify(out: Path, report: dict) -> dict:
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
    max_area = max(
        (pair.get("area_official_polygon", 0.0) for pair in audit["pairs_below_1e-4"]),
        default=0.0,
    )
    return report | {
        "official": validation,
        "candidate_sha256": sha256_file(candidate),
        "max_official_area": max_area,
        "strict_shape_status": audit["strict_shape_status"],
        "improvement_vs_round5": CONFIG["round5_reference_radius"] - validation["score"],
        "run_status": "keep"
        if validation["score"] < report["source_official_radius"]
        else "discard",
    }


def main() -> None:
    os.chdir(ROOT)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=SOURCE)
    parser.add_argument("--run-id", default="r6_area_slp")
    args = parser.parse_args()
    out = Path("experiments/runs") / args.run_id
    out.mkdir()
    source_files = (
        Path("experiments/r6_area.py"),
        Path("experiments/r5_area.py"),
        Path("src/semipack/geometry.py"),
        Path("src/semipack/official.py"),
        Path("uv.lock"),
    )
    write_report(
        out / "manifest.json",
        {
            "run_id": out.name,
            "created_utc": datetime.now(UTC).isoformat(timespec="seconds"),
            "hypothesis": "Including both diameter endpoints improves the verified six-decimal radius.",
            "method": "Endpoint-aware sequential LP with cached polygon area Jacobians",
            "expected_observation": "Smaller containment model errors and an improved rounded projection",
            "command": shlex.join([sys.executable, *sys.argv]),
            "source": str(args.source),
            "source_sha256": sha256_file(args.source),
            "scorer_commit": SCORER_COMMIT,
            "solver_files_sha256": {str(path): sha256_file(path) for path in source_files},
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
        report = search(out, args.source)
        write_report(out / "search.json", report)
        result = verify(out, report)
        write_report(out / "result.json", result)
        print(json.dumps(result, indent=2), flush=True)
    except BaseException as exc:
        (out / "errors.log").write_text(f"{type(exc).__name__}: {exc}\n", encoding="utf-8")
        raise


if __name__ == "__main__":
    main()
