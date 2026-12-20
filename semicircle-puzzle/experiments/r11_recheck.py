"""Independent phase block and a strict version of the assignment problem."""

from __future__ import annotations

import argparse
import json
import time
from collections import Counter
from pathlib import Path

from r5_area import State, write_report
from r7_contacts import begin, checkpoint, contacts, finish
from r8_grid import CONFIG as BASE
from r8_grid import Lattice, search
from r8_joint import MICRO, guard_bands, read_state, walls
from r9_angles import representatives

# isort: split
import numpy as np
from scipy.stats.qmc import Halton

from semipack.geometry import PairTable, min_enclosing_circle, pair_clearance
from semipack.io import sha256_file
from semipack.official import score_file

SOURCES = {
    "a": ("r7a_strict/continuous_4", "round7_strict"),
    "b": ("r9b_angles/joint", "round9_official"),
    "c": ("r9a_angles/joint", "round9_guarded"),
}
START = 2**21
CLEARANCE = 1e-10


class NextBlock:
    def __init__(self):
        self.sampler = Halton(3, scramble=False)
        self.sampler.fast_forward(START)

    def __call__(self, rows, sample, count):
        return representatives(rows, self.sampler.random(len(sample)), count)


def strict_slopes(rows, pairs):
    """At parallel diameters both ends of the shared interval can control clearance."""
    g = pair_clearance(rows[:, :2], rows[:, 2], pairs, grad=True)
    parallel = np.flatnonzero(np.abs(np.sin(rows[pairs.i, 2] - rows[pairs.j, 2])) < 1e-8)
    idx = np.r_[np.arange(pairs.count), parallel]
    slope_i = g.dti[idx]
    slope_j = g.dtj[idx]
    if len(parallel):
        lever = g.dti[parallel] + g.dtj[parallel]
        slope_i[parallel] = np.maximum(-1, lever - 1)
        slope_i[pairs.count :] = np.minimum(1, lever + 1)
        slope_j[parallel] = lever - slope_i[parallel]
        slope_j[pairs.count :] = lever - slope_i[pairs.count :]
    left = np.column_stack((g.ux[idx], g.uy[idx], -slope_i))
    right = np.column_stack((-g.ux[idx], -g.uy[idx], -slope_j))
    return PairTable(pairs.i[idx], pairs.j[idx]), left, right, (g.sd[idx] - CLEARANCE) / MICRO


class StrictLattice(Lattice):
    def __init__(self, state, pairs):
        self.state = state
        self.pose_grid = NextBlock()
        self.pairs, self.left, self.right, self.limit = strict_slopes(state.placements, pairs)
        self.edges = np.column_stack(self.pairs)
        rho, jac = walls(state)
        self.wall_ids = np.argmax(np.abs(jac[:, :-3]), axis=1) // 3
        self.wall_grad = jac[:, :-3].reshape(len(jac), -1, 3)[np.arange(len(jac)), self.wall_ids]
        self.wall_error = (rho - state.radius) / MICRO


def strict_search(out, state, best, deadline, config):
    pairs = PairTable.upper(15)
    model = StrictLattice(state, contacts(state.placements, 1e-4))
    batch = config["batch"]
    counts = Counter()
    with (out / "grid.jsonl").open("w") as log:
        for offset in range(0, config["max_phases"], batch):
            if time.perf_counter() >= deadline:
                break
            ok, bounds, rows = model.project(range(batch), 24, (best - state.radius) / MICRO + 0.04)
            counts["phases"] += batch
            counts["feasible"] += len(ok)
            for k in np.argsort(bounds)[:6]:
                trial = rows[k]
                sd = pair_clearance(trial[:, :2], trial[:, 2], pairs)
                if min(sd) < CLEARANCE:
                    counts["clearance_rejected"] += 1
                    continue
                radius = min_enclosing_circle(trial[:, :2], trial[:, 2])[2]
                if radius < best - 1e-12:
                    best = checkpoint(
                        out,
                        trial,
                        best,
                        counts,
                        log,
                        {"phase": START + offset + int(ok[k]), "clearance": float(min(sd))},
                    )
            if offset % (50 * batch) == 0:
                write_report(out / "progress.json", {"counts": counts, "best": best})
    return best, counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("arm", choices=SOURCES)
    parser.add_argument("--run-id")
    args = parser.parse_args()
    start, fallback = SOURCES[args.arm]
    initial = Path("experiments/runs") / (start + ".json")
    source = Path("solutions") / (fallback + ".json")
    out = Path("experiments/runs") / (args.run_id or f"r11{args.arm}_block")
    config = BASE | {
        "budget_s": 150,
        "continuous_s": 0,
        "initial": str(initial),
        "initial_sha256": sha256_file(initial),
        "slack": 0.00005,
        "dense_guard": args.arm == "c",
        "choice_counts": [24, 24],
        "start": START,
        "joint_steps": 0,
        "max_phases": 2**20,
        "signed_clearance_min": CLEARANCE if args.arm == "a" else None,
    }
    files = [
        Path("experiments") / p
        for p in (
            "r11_recheck.py",
            "r9_angles.py",
            "r8_joint.py",
            "r8_grid.py",
            "r7_contacts.py",
            "r6_area.py",
            "r5_area.py",
            "grid_csp.cpp",
            "grid_csp.py",
        )
    ]
    manifest = begin(
        out,
        source,
        config,
        "Disjoint phase block and contact assignment",
        "Replicate the 24-option method with a new phase block for " + fallback,
        files,
    )
    base = score_file(source)
    wall, cpu = time.perf_counter(), time.process_time()
    deadline = wall + config["budget_s"]
    if args.arm == "a":
        vec = np.array(json.loads(initial.read_text()))
        state = State(vec[:-1].reshape(3, 15).T, np.zeros(2), vec[-1])
        best, counts = strict_search(out, state, base.score, deadline, config)
    else:
        state = read_state(initial)
        pairs = contacts(state.placements, 0.0001)
        caps = (
            guard_bands(state.placements, pairs, config["slack"])
            if config["dense_guard"]
            else np.full(pairs.count, (1 - config["slack"]) * MICRO)
        )
        model = Lattice(state, pairs, config["slack"], caps=caps, pose_grid=NextBlock())
        best, counts = search(out, state, pairs, base.score, deadline, model=model, config=config)
    finish(
        out,
        manifest,
        {
            "source_official_radius": base.score,
            "best_official_radius": best,
            "search_wall_s": time.perf_counter() - wall,
            "search_cpu_s": time.process_time() - cpu,
            "continuous_radius": state.radius,
            "counts": counts,
        },
    )


if __name__ == "__main__":
    main()
