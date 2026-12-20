"""Compare two independent branches at the same unrounded area cap."""

import time
from pathlib import Path

import numpy as np
from _ledger import now_utc
from check_isomorphism import isomorphic
from r5_area import State, write_report
from r7_contacts import contacts
from r8_grid import Lattice
from r8_joint import read_state
from r12_search import CAP
from r13c_stress import analytic_response, constraints, flexes, stresses
from r14a import restore

from semipack.io import sha256_file
from semipack.model import PairTable
from semipack.tolerance import official_pair_areas

RUNS = Path("experiments/runs")
A = RUNS / "r8a_joint/joint_1.json"
B = RUNS / "r9b_angles/joint.json"


def graph(rows: np.ndarray, cutoff: float = 1e-4) -> list:
    adjacency = [[None] * len(rows) for _ in rows]
    pairs = contacts(rows, cutoff)
    for i, j in zip(*pairs, strict=True):
        adjacency[i][j] = adjacency[j][i] = "contact"
    return adjacency


def aligned(state: State) -> State:
    """Put the vertex with two active endpoints at the gauge index used in R14."""
    p = state.placements.copy()
    normal = np.column_stack([np.cos(p[:, 2]), np.sin(p[:, 2])])
    idx = np.flatnonzero(
        np.abs(((p[:, :2] - state.center) * normal).sum(axis=1) + np.sqrt(state.radius**2 - 1))
        < 1e-6
    )
    if len(idx) != 1:
        raise ValueError("Expected a unique double support")
    p[[1, idx[0]]] = p[[idx[0], 1]]
    return State(p, state.center, state.radius)


def refine(state: State, deadline: float) -> tuple[State, list]:
    s = aligned(state)
    pairs = contacts(s.placements, 1e-4)
    model = Lattice(s, pairs, 0, caps=np.full(pairs.count, CAP))
    if pairs.count != 30 or model.wall_ids.tolist()[:2] != [1, 1] or len(model.wall_ids) != 11:
        raise ValueError("The fixed R14 chart is inapplicable")
    history = []
    for iteration in range(32):
        if time.process_time() > deadline:
            break
        a, scale = constraints(model, np.zeros(45))
        basis = flexes(a)
        if not iteration:
            model, _ = restore(model, basis, np.zeros(4))
            continue
        weights = stresses(a)
        h = np.array(analytic_response(model, scale, weights, basis)["weighted_curvature"])
        h = (h + h.T) / 2
        eigen = np.linalg.eigvalsh(h)
        move = np.linalg.solve(h + np.eye(4) * max(0, 0.0001 - eigen[0]), -basis[-1])
        norm = np.linalg.norm(move)
        history.append(
            {
                "radius": model.state.radius,
                "slope": np.linalg.norm(basis[-1]),
                "stress_min": min(weights),
                "eigen": eigen.tolist(),
                "step": norm,
                "area_residual": max(abs(model.limit)) * 1e-6,
                "wall_residual": max(abs(model.wall_error)) * 1e-6,
            }
        )
        if norm < 1e-10:
            break
        move *= min(1, 0.0005 / norm)
        for _ in range(9):
            trial, _ = restore(model, basis, move)
            if trial and trial.state.radius < model.state.radius + 1e-14:
                model = trial
                break
            move *= 0.5
        else:
            break
    return model.state, history


def main():
    out = RUNS / "r35a_compare"
    out.mkdir()
    start, cpu = time.perf_counter(), time.process_time()
    write_report(
        out / "manifest.json",
        {
            "method": "Gauge-normalized tangent Newton",
            "hypothesis": "Seed 44 can change the continuous ordering after polishing.",
            "budget_cpu_s": 160,
            "started": now_utc(),
            "inputs": {str(p): sha256_file(p) for p in (A, B)},
            "source_sha256": sha256_file(Path(__file__)),
            "cap": CAP,
        },
    )
    report = {}
    states = []
    for tag, path in zip("ab", (A, B), strict=True):
        state, hist = refine(read_state(path), cpu + 160)
        rows = state.placements
        states.append(rows)
        areas = official_pair_areas(rows[:, :2], rows[:, 2], PairTable.upper(15))
        write_report(
            out / f"{tag}.json",
            {"placements": rows.tolist(), "center": state.center.tolist(), "radius": state.radius},
        )
        report[tag] = {
            "history": hist,
            "max_area": max(areas),
            "active": int(sum(areas > 0)),
            "radius": state.radius,
        }
        print(tag, len(hist), hist[-1])
    mapping = isomorphic(*map(graph, states))
    print("isomorphism", mapping)
    report.update(
        mapping=mapping, cpu_s=time.process_time() - cpu, wall_s=time.perf_counter() - start
    )
    write_report(out / "result.json", report)


if __name__ == "__main__":
    main()
