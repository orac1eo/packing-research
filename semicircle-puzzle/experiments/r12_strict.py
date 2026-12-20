"""Round 12 B2: strict active-set polishing and expanded angle assignments."""

from __future__ import annotations

import argparse
import json
import shutil
import time
from collections import Counter
from pathlib import Path

from r5_area import THREAD_ENV, State, write_report
from r7_contacts import begin, checkpoint, contacts
from r7_strict import validate_checkpoint
from r8_grid import choices
from r8_joint import MICRO, walls
from r11_recheck import CLEARANCE, StrictLattice, strict_slopes

# isort: split
import numpy as np
from scipy.optimize import linprog
from scipy.stats.qmc import Halton

from semipack.geometry import PairTable, min_enclosing_circle, pair_clearance
from semipack.io import sha256_file
from semipack.official import load_solution, score_file

INITIAL = Path("experiments/runs/r7a_strict/continuous_4.json")
SOURCE = Path("solutions/round11_strict.json")
PAIRS = PairTable.upper(15)
CONFIG = {
    "seed": 1203,
    "budget_s": 480,
    "threads": THREAD_ENV,
    "processes": 1,
    "batch": 256,
    "initial": str(INITIAL),
    "initial_sha256": sha256_file(INITIAL),
    "signed_clearance_min": CLEARANCE,
    "active_target": 5e-9,
    "active_max_steps": 32,
    "active_initial_trust_micro": 1.0,
    "angle_turns": list(range(-8, 9)),
    "angle_error_targets_micro": np.linspace(-0.7, 0.7, 8).tolist(),
    "choices": 32,
    "node_budget": 100,
    "local_angle_half_width_rad": 2e-5,
    "phase_order": ["polished global", "polished local", "original global", "original local"],
    "ceiling_slack_micro": 0.04,
}


def expanded_bank(rows, sample, count):
    """Combine four position choices with eight precise angle representatives."""
    if count != 32:
        raise ValueError("Expected 32 choices")
    options, delta = choices(rows, sample, 8)
    theta = options[:, :, 0, 2] - delta[:, :, 0, 2]
    equivalent = theta[:, :, None] + np.array(CONFIG["angle_turns"]) * (2 * np.pi / MICRO)
    desired = np.array(CONFIG["angle_error_targets_micro"])
    target = equivalent[:, :, :, None] + desired
    grid = np.rint(target)
    error = grid - equivalent[:, :, :, None]
    index = np.argmin(np.abs(error - desired), axis=2, keepdims=True)
    best_angle = np.take_along_axis(grid, index, axis=2).squeeze(axis=2)
    best_error = np.take_along_axis(error, index, axis=2).squeeze(axis=2)
    options = np.repeat(options[:, :, ::2], 8, axis=2)
    delta = np.repeat(delta[:, :, ::2], 8, axis=2)
    options[:, :, :, 2] = np.tile(best_angle, (1, 1, 4))
    delta[:, :, :, 2] = np.tile(best_error, (1, 1, 4))
    return options, delta


def centered(rows):
    x, y, radius = min_enclosing_circle(rows[:, :2], rows[:, 2])
    rows = rows.copy()
    rows[:, :2] -= (x, y)
    return State(rows, np.zeros(2), radius)


def polish(state, out, deadline):
    """Minimize the radius in a trust region using contact and wall slopes."""
    history = []
    trust = CONFIG["active_initial_trust_micro"]
    margin = CONFIG["active_target"]
    for step_id in range(CONFIG["active_max_steps"]):
        if time.perf_counter() >= deadline or trust < 0.001:
            break
        near = contacts(state.placements, 1e-4)
        pairs, left, right, limit = strict_slopes(state.placements, near)
        limit -= (margin - CLEARANCE) / MICRO
        a = np.zeros((pairs.count, 48))
        for idx, (i, j) in enumerate(zip(pairs.i, pairs.j, strict=True)):
            a[idx, 3 * i:3 * i + 3] = left[idx]
            a[idx, 3 * j:3 * j + 3] = right[idx]
        rho, wall = walls(state)
        bounds = [(-trust, trust)] * 45 + [(0, 0), (0, 0), (None, None)]
        bounds[2] = (0, 0)
        result = linprog(
            np.r_[np.zeros(47), 1.0],
            A_ub=np.vstack((a, wall)),
            b_ub=np.r_[limit, (state.radius - rho) / MICRO],
            bounds=bounds,
            method="highs-ds",
        )
        record = {"step": step_id, "trust_micro": trust, "success": bool(result.success)}
        if result.success:
            trial = centered(state.placements + MICRO * result.x[:45].reshape(15, 3))
            clearance = pair_clearance(trial.placements[:, :2], trial.placements[:, 2], PAIRS)
            accept = min(clearance) >= margin - 1e-10 and trial.radius < state.radius - 1e-12
            record.update(
                radius=trial.radius,
                min_clearance=float(min(clearance)),
                accepted=bool(accept),
            )
            if accept:
                state = trial
                trust = min(2.0, trust * 1.5)
            else:
                trust *= 0.5
        else:
            record["message"] = result.message
            trust *= 0.5
        history.append(record)
        write_report(out / "active_set.json", history)
    return state


def search(out, initial, source_rows, best, deadline):
    polished = polish(initial, out, deadline)
    states = [polished, initial]
    write_report(
        out / "continuous.json",
        [
            {
                "placements": s.placements.tolist(),
                "radius": s.radius,
                "clearance": float(min(pair_clearance(
                    s.placements[:, :2], s.placements[:, 2], PAIRS
                ))),
            }
            for s in states
        ],
    )
    models = [StrictLattice(state, contacts(state.placements, 1e-4)) for state in states]
    for model in models:
        model.pose_grid = expanded_bank
    angle = float(np.angle(np.mean(np.exp(1j * (initial.placements[:, 2] - source_rows[:, 2])))))
    samplers = [Halton(3, scramble=True, seed=CONFIG["seed"] + i) for i in range(4)]
    counts = Counter()
    batch = CONFIG["batch"]
    iteration = 0
    with (out / "grid.jsonl").open("w") as log:
        while time.perf_counter() < deadline - 0.2:
            mode = iteration % 4
            model = models[mode // 2]
            sample = samplers[mode].random(batch)
            if mode % 2:
                local_angle = angle + (2 * sample[:, 2] - 1) * CONFIG["local_angle_half_width_rad"]
                sample[:, 2] = (local_angle / (2 * np.pi) + 0.5) % 1.0
            ceiling = (best - model.state.radius) / MICRO + CONFIG["ceiling_slack_micro"]
            ok, bounds, rows = model.project(sample, CONFIG["choices"], ceiling)
            mode_name = CONFIG["phase_order"][mode]
            phase_start = counts[f"{mode_name} phases"]
            counts[f"{mode_name} phases"] += batch
            counts[f"{mode_name} feasible"] += len(ok)
            for k in np.argsort(bounds):
                if time.perf_counter() >= deadline - 0.2:
                    break
                trial = rows[k]
                sd = pair_clearance(trial[:, :2], trial[:, 2], PAIRS)
                if min(sd) < CLEARANCE:
                    counts["clearance_rejected"] += 1
                    continue
                radius = min_enclosing_circle(trial[:, :2], trial[:, 2])[2]
                if radius >= best - 1e-12:
                    counts["radius_rejected"] += 1
                    continue
                best = checkpoint(
                    out, trial, best, counts, log,
                    {
                        "mode": mode_name,
                        "phase": phase_start + int(ok[k]),
                        "clearance": float(min(sd)),
                    },
                )
            iteration += 1
            if iteration % 32 == 0:
                write_report(out / "progress.json", {"counts": counts, "best": best})
    return best, counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-id", default="r12b2_strict")
    args = parser.parse_args()
    out = Path("experiments/runs") / args.run_id
    files = [
        Path("experiments") / p for p in (
            "r12_strict.py", "r11_recheck.py", "r9_angles.py", "r8_grid.py", "r8_joint.py",
            "r7_contacts.py", "r7_strict.py", "r6_area.py", "r5_area.py", "grid_csp.cpp", "grid_csp.py"
        )
    ]
    manifest = begin(
        out, SOURCE, CONFIG,
        "Strict active-set with expanded angle assignment",
        "Polish the independent continuous state and sample 32-choice angle banks globally and "
        "near the round-11 phase to reduce the strict radius.",
        files,
    )
    baseline = score_file(SOURCE)
    assert baseline.valid
    vec = np.array(json.loads(INITIAL.read_text()))
    initial = State(vec[:-1].reshape(3, 15).T, np.zeros(2), vec[-1])
    source_rows = np.array([[s.x, s.y, s.theta] for s in load_solution(SOURCE)])
    wall, cpu = time.perf_counter(), time.process_time()
    best, counts = search(out, initial, source_rows, baseline.score, wall + CONFIG["budget_s"])
    report = {
        "source_official_radius": baseline.score,
        "best_official_radius": best,
        "search_wall_s": time.perf_counter() - wall,
        "search_cpu_s": time.process_time() - cpu,
        "counts": counts,
        "config_sha256": manifest["config_sha256"],
    }
    write_report(out / "search.json", report)
    audit_wall, audit_cpu = time.perf_counter(), time.process_time()
    for path in sorted((out / "incumbents").glob("*.json")):
        validate_checkpoint(path)
    audit = validate_checkpoint(out / "candidate.json")
    assert audit["official"]["score"] == best
    shutil.copyfile(out / "candidate.audit.json", out / "audit.json")
    report.update(
        official=audit["official"],
        strict_shape_status=audit["strict_shape_status"],
        min_pair_clearance=audit["exact"]["min_pair_clearance"],
        candidate_sha256=sha256_file(out / "candidate.json"),
        run_status="keep" if best < baseline.score else "discard",
        validation_wall_s=time.perf_counter() - audit_wall,
        validation_cpu_s=time.process_time() - audit_cpu,
    )
    write_report(out / "result.json", report)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
