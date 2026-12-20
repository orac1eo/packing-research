"""Test conditional angular choices at the lattice points of a rigid phase."""

from __future__ import annotations

import argparse
import time
from pathlib import Path

from r7_contacts import begin, contacts, finish
from r8_grid import CONFIG as BASE
from r8_grid import Lattice, choices, search
from r8_joint import MICRO, guard_bands, read_state

# isort: split
import numpy as np
from scipy.stats.qmc import Halton

from semipack.io import sha256_file
from semipack.official import score_file

PHASES = [41138, 206550, 355276, 421185, 36783, 109634, 1039005, 166615]
LOCAL_COUNT = 8192


def phase_centers():
    centers = []
    for phase in PHASES:
        sampler = Halton(3, scramble=False)
        sampler.fast_forward(phase)
        centers.append(sampler.random(1)[0])
    return np.array(centers)


def response(model):
    """Least-squares angular correction for a displacement with neighbors frozen."""
    g = np.zeros((len(model.left) + len(model.wall_ids), 15, 3))
    index = np.arange(len(model.left))
    g[index, model.pairs.i] = model.left
    g[index, model.pairs.j] = model.right
    g[len(index) + np.arange(len(model.wall_ids)), model.wall_ids] = model.wall_grad
    g /= np.linalg.norm(g.reshape(len(g), -1), axis=1)[:, None, None]
    denominator = (g[:, :, 2] ** 2).sum(axis=0)
    return -np.einsum("ki,kia->ia", g[:, :, 2], g[:, :, :2]) / np.maximum(
        denominator[:, None], 0.02
    )


def turn_table():
    """Tabulate the closest wrapped microradian representative for each fractional target."""
    turns = np.arange(-4, 5) * (2 * np.pi / MICRO)
    phases = np.arange(16384) / 16384
    error = phases[:, None] + turns
    return turns[np.argmin(np.abs(error - np.rint(error)), axis=1)]


def angle_grid(rows, sample, coeff, table):
    options, delta = choices(rows, sample, 8)
    options = options[:, :, ::2]
    delta = delta[:, :, ::2]
    theta = options[:, :, 0, 2] - delta[:, :, 0, 2]
    predicted = np.einsum("bikd,id->bik", delta[:, :, :, :2], coeff)
    targets = (
        theta[:, :, None, None]
        + np.clip(predicted, -1, 1)[:, :, :, None]
        + np.arange(-3.5, 4) * 0.22
    )
    shift = table[np.rint(targets * 16384).astype(np.int64) & 16383]
    angles = np.rint(targets + shift).reshape(len(sample), 15, 32)
    bank = np.repeat(options, 8, axis=2)
    bank[:, :, :, 2] = angles
    errors = np.repeat(delta, 8, axis=2)
    errors[:, :, :, 2] = angles - shift.reshape(angles.shape) - theta[:, :, None]
    return bank, errors


class PoseGrid:
    """Replay successful phase neighborhoods, then use fresh points."""

    def __init__(self, coeff):
        self.coeff = coeff
        self.table = turn_table()
        self.centers = phase_centers()
        self.offset = 0
        self.fresh = Halton(3, scramble=False)
        self.fresh.fast_forward(2**20)

    def __call__(self, rows, sample, count):
        if self.offset < LOCAL_COUNT:
            idx = self.offset + np.arange(len(sample))
            center = self.centers[idx % len(self.centers)]
            sample = (center + (sample - 0.5) * [1.0, 1.0, 1.5e-6]) % 1.0
        else:
            sample = self.fresh.random(len(sample))
        self.offset += len(sample)
        return angle_grid(rows, sample, self.coeff, self.table)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("arm", choices=("a", "b", "c"))
    parser.add_argument("--run-id")
    args = parser.parse_args()
    guarded = args.arm == "a"
    source = Path("solutions/round9_guarded.json" if guarded else "solutions/round9_official.json")
    initial = Path("experiments/runs") / ("r9a_angles" if guarded else "r9b_angles") / "joint.json"
    out = Path("experiments/runs") / (args.run_id or f"r10{args.arm}_conditional")
    config = BASE | {
        "budget_s": 150,
        "continuous_s": 0,
        "initial": str(initial),
        "initial_sha256": sha256_file(initial),
        "slack": 0.00005,
        "dense_guard": guarded,
        "choice_counts": [32, 32],
        "conditional": args.arm != "c",
        "joint_steps": 0,
        "local_phases": PHASES,
        "local_count": LOCAL_COUNT,
        "max_phases": 2**19,
    }
    files = [
        Path("experiments") / p
        for p in (
            "r10_conditional.py",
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
        "Conditional orientation banks",
        "Test position-dependent grid assignments and phase reuse",
        files,
    )
    base = score_file(source)
    state = read_state(initial)
    pairs = contacts(state.placements, 0.0001)
    wall, cpu = time.perf_counter(), time.process_time()
    caps = (
        guard_bands(state.placements, pairs, config["slack"])
        if guarded
        else np.full(pairs.count, (1 - config["slack"]) * MICRO)
    )
    model = Lattice(state, pairs, config["slack"], caps=caps)
    model.pose_grid = PoseGrid(response(model) if config["conditional"] else np.zeros((15, 2)))
    best, counts = search(
        out, state, pairs, base.score, wall + config["budget_s"], model=model, config=config
    )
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
