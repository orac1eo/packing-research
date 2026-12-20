"""Joint contact refinement and discrete lattice assignment on two independent graphs."""

from __future__ import annotations

import argparse
import time
from collections import Counter
from itertools import product
from pathlib import Path

from r5_area import THREAD_ENV, write_report
from r7_contacts import begin, checkpoint, finish
from r8_joint import MICRO, continuous, dense_areas, guard_bands, walls

# isort: split
import numpy as np
from grid_csp import solve
from scipy.stats.qmc import Halton

from semipack.caps import ContactPatches
from semipack.geometry import min_enclosing_circle
from semipack.io import sha256_file
from semipack.official import score_file

FALLBACK = Path("solutions/round7_official.json")
CONFIG = {
    "budget_s": 240,
    "continuous_s": 70,
    "batch": 512,
    "slack": 0.0004,
    "max_phases": 2**21,
    "node_budget": 100,
    "threads": THREAD_ENV,
    "choice_counts": [8, 27],
    "joint_steps": 2,
}


def choices(rows, phases, count):
    """Rigid phases and grid deviations expressed in the unrotated local frame."""
    angle = (2 * phases[:, 2] - 1) * np.pi
    c, s = np.cos(angle), np.sin(angle)
    rotation = np.stack((c, -s, s, c), axis=1).reshape(-1, 2, 2)
    ideal = np.empty((len(phases), len(rows), 3))
    ideal[:, :, :2] = rows[:, :2] @ rotation + MICRO * (phases[:, None, :2] - 0.5)
    ideal[:, :, 2] = (rows[:, 2] - angle[:, None] + np.pi) % (2 * np.pi) - np.pi
    grid = ideal / MICRO
    low = np.floor(grid) if count == 8 else np.rint(grid) - 1
    offsets = np.array(list(product(range(2 if count == 8 else 3), repeat=3)))
    options = low[:, :, None, :] + offsets
    error = options - grid[:, :, None, :]
    error[:, :, :, :2] = error[:, :, :, :2] @ rotation[:, None].transpose(0, 1, 3, 2)
    return options, error


class Lattice:
    def __init__(self, state, pairs, slack, caps=None, pose_grid=choices):
        rows = state.placements
        self.state = state
        self.pairs = pairs
        self.edges = np.column_stack(pairs)
        patch = ContactPatches(rows, pairs, 1e-7)
        self.pose_grid = pose_grid
        if caps is None:
            caps = guard_bands(rows, pairs, slack)
        g = patch.jacobian(rows, pairs, 1e-9)
        ix = np.arange(pairs.count)
        self.left = g[ix, pairs.i]
        self.right = g[ix, pairs.j]
        self.limit = (caps - patch.areas(rows)) / MICRO
        rho, jac = walls(state)
        self.wall_ids = np.argmax(np.abs(jac[:, :-3]), axis=1) // 3
        self.wall_grad = jac[:, :-3].reshape(len(jac), -1, 3)[np.arange(len(jac)), self.wall_ids]
        self.wall_error = (rho - state.radius) / MICRO

    def project(self, sample, count, ceiling):
        options, delta = self.pose_grid(self.state.placements, sample, count)
        cost = np.full(delta.shape[:3], -100.0)
        for i, g, err in zip(self.wall_ids, self.wall_grad, self.wall_error, strict=True):
            cost[:, i] = np.maximum(cost[:, i], delta[:, i] @ g + err)
        cost[cost > ceiling] = 1e6
        left = np.einsum("bmki,mi->bmk", delta[:, self.pairs.i], self.left)
        right = np.einsum("bmki,mi->bmk", delta[:, self.pairs.j], self.right)
        assign = solve(cost, self.edges, left, right, self.limit, CONFIG["node_budget"])
        ok = np.flatnonzero(assign[:, 0] >= 0)
        key = (ok[:, None], np.arange(len(cost[0])), assign[ok])
        bound = cost[key].max(axis=1)
        return ok, bound, options[key] * MICRO


def search(out, state, pairs, best, deadline, *, model=None, config=CONFIG):
    if model is None:
        model = Lattice(state, pairs, config["slack"])
    sequence = Halton(3, scramble=False)
    counts = Counter()
    batch = config["batch"]
    with (out / "grid.jsonl").open("w") as log:
        for offset in range(0, config["max_phases"], batch):
            if time.perf_counter() >= deadline:
                break
            count = config["choice_counts"][(offset // batch) % 2]
            ceiling = min(config.get("ceiling", 1.3), (best - state.radius) / MICRO + 0.06)
            ok, bounds, rows = model.project(sequence.random(batch), count, ceiling)
            counts[f"phases_{count}"] += batch
            counts[f"feasible_{count}"] += len(ok)
            for index in np.argsort(bounds)[:6]:
                if time.perf_counter() >= deadline:
                    break
                trial = rows[index]
                actual = ContactPatches(trial, pairs, 1e-7).areas(trial)
                if max(actual) > MICRO:
                    counts["cap_rejected"] += 1
                    continue
                r = min_enclosing_circle(trial[:, :2], trial[:, 2])[2]
                if r >= best - 1e-12:
                    counts["radius_rejected"] += 1
                    continue
                dense = dense_areas(trial, pairs)
                if config.get("dense_guard", True) and max(dense) > 0.99999 * MICRO:
                    counts["dense_rejected"] += 1
                    continue
                best = checkpoint(
                    out,
                    trial,
                    best,
                    counts,
                    log,
                    {
                        "phase": offset + int(ok[index]),
                        "choices": count,
                        "max_area": float(max(actual)),
                        "max_dense": float(max(dense)),
                    },
                )
            if offset % (batch * 10) == 0:
                write_report(out / "progress.json", {"counts": counts, "best": best})
    return best, counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("arm", choices=("a", "b"))
    parser.add_argument("--run-id")
    args = parser.parse_args()
    base = "b" if args.arm == "a" else "c"
    initial = Path(f"experiments/runs/r7{base}_contacts/last.json")
    config = CONFIG | {"initial": str(initial), "initial_sha256": sha256_file(initial)}
    out = Path("experiments/runs") / (args.run_id or f"r8{args.arm}_joint")
    files = [
        Path("experiments") / p
        for p in (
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
        FALLBACK,
        config,
        "Joint contact SLSQP and lattice assignment",
        "Coordinated rounding improves the round-7 best file on graph " + base,
        files,
    )
    base = score_file(FALLBACK)
    wall, cpu = time.perf_counter(), time.process_time()
    state, pairs = continuous(initial, out, config, wall + config["continuous_s"])
    elapsed = time.perf_counter() - wall
    best, counts = search(out, state, pairs, base.score, wall + config["budget_s"])
    finish(
        out,
        manifest,
        {
            "source_official_radius": base.score,
            "best_official_radius": best,
            "search_wall_s": time.perf_counter() - wall,
            "search_cpu_s": time.process_time() - cpu,
            "continuous_wall_s": elapsed,
            "continuous_radius": state.radius,
            "counts": counts,
        },
    )


if __name__ == "__main__":
    main()
