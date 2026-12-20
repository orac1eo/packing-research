"""Compare angle representatives before six-decimal rounding."""

from __future__ import annotations

import argparse
import time
from pathlib import Path

from r5_area import write_report
from r7_contacts import begin, contacts, finish
from r8_grid import CONFIG as BASE
from r8_grid import Lattice, choices, search
from r8_joint import MICRO, dense_areas, guard_bands, read_state, refine

# isort: split
import numpy as np

from semipack.io import sha256_file
from semipack.official import score_file

SOURCE = Path("solutions/round8_official.json")
INITIAL = Path("experiments/runs/r8b_joint/joint_1.json")


def representatives(rows, sample, count):
    if count == 27:
        return choices(rows, sample, count)
    options, delta = choices(rows, sample, 8)
    # Shift the ideal orientation by full turns before quantization.
    # Delta is the physical error measured modulo a complete turn.
    result = []
    errors = []
    theta = options[:, :, 0, 2] - delta[:, :, 0, 2]
    for k in (-1, 0, 1):
        target = theta + k * (2 * np.pi / MICRO)
        bank = options.copy()
        bank[:, :, :, 2] = np.floor(target)[:, :, None] + np.arange(8) % 2
        deviations = delta.copy()
        deviations[:, :, :, 2] = bank[:, :, :, 2] - target[:, :, None]
        result.append(bank)
        errors.append(deviations)
    return np.concatenate(result, axis=2), np.concatenate(errors, axis=2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("arm", choices=("a", "b", "c"))
    parser.add_argument("--run-id")
    args = parser.parse_args()
    out = Path("experiments/runs") / (args.run_id or f"r9{args.arm}_angles")
    count = 27 if args.arm == "c" else 24
    config = BASE | {
        "budget_s": 160,
        "continuous_s": 32,
        "initial": str(INITIAL),
        "initial_sha256": sha256_file(INITIAL),
        "slack": 0.00005,
        "choice_counts": [count, count],
        "dense_guard": args.arm != "b",
        "ceiling": 0.70,
        "joint_steps": 1,
        "max_phases": 2**20,
    }
    files = [
        Path("experiments") / p
        for p in (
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
        SOURCE,
        config,
        "Angle grid and joint contact assignment",
        "Test rounding loss and dense margin on the independent round-8 graph",
        files,
    )
    base = score_file(SOURCE)
    initial = read_state(INITIAL)
    pairs = contacts(initial.placements, 0.0001)
    wall, cpu = time.perf_counter(), time.process_time()

    def targets(rows):
        if config["dense_guard"]:
            return guard_bands(rows, pairs, config["slack"])
        return np.full(pairs.count, (1 - config["slack"]) * MICRO)

    with (out / "joint.jsonl").open("w") as log:
        state = refine(
            initial, pairs, targets(initial.placements), wall + config["continuous_s"], log
        )
    caps = targets(state.placements)
    write_report(
        out / "joint.json",
        {
            "radius": float(state.radius),
            "center": state.center.tolist(),
            "placements": state.placements.tolist(),
            "caps": caps.tolist(),
            "dense": dense_areas(state.placements, pairs).tolist(),
        },
    )
    elapsed = time.perf_counter() - wall
    model = Lattice(state, pairs, config["slack"], caps=caps, pose_grid=representatives)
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
            "continuous_wall_s": elapsed,
            "continuous_radius": state.radius,
            "counts": counts,
        },
    )


if __name__ == "__main__":
    main()
