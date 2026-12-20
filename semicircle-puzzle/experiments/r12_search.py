"""Native phase search with canonical signed angles and a movable circle center."""

from __future__ import annotations

import argparse
import json
import time
from collections import Counter
from itertools import combinations
from pathlib import Path

from r5_area import THREAD_ENV, write_report
from r6_area import verify
from r7_contacts import begin, checkpoint, contacts
from r8_grid import Lattice
from r8_joint import MICRO, read_state
from r12_phases import project

# isort: split
import numpy as np
from scipy.stats.qmc import Halton

from semipack.caps import ContactPatches
from semipack.geometry import min_enclosing_circle
from semipack.io import sha256_file
from semipack.official import score_file

BASE = Path("solutions/round9_accepted.json")
INITIAL = Path("experiments/runs/r9b_angles/joint.json")
REPAIR_PHASES = [41138, 206550, 355276, 421185, 36783, 109634, 1039005, 166615]
BATCH = 8192
TRIALS = 2**24
CAP = 0.999997 * MICRO


def phase_batch(seed, offset, size):
    """Seed each block independently for constant-time replay."""
    samples = np.random.default_rng([seed, offset]).random((size, 3))
    if offset == 0:
        for j, index in enumerate(REPAIR_PHASES):
            halton = Halton(3, scramble=False)
            halton.fast_forward(index)
            anchor = halton.random(1)[0]
            sub = samples[j :: len(REPAIR_PHASES)]
            sub[:] = (anchor + (sub - 0.5) * [1, 1, 1.8e-6]) % 1
            sub[0] = anchor
    return samples


def dual_bounds(model):
    """Convex combinations of wall normals whose center contributions cancel."""
    directions = model.wall_grad[:, :2]
    weights = []
    for triple in combinations(range(len(directions)), 3):
        matrix = np.vstack((directions[list(triple)].T, [1.0, 1.0, 1.0]))
        if abs(np.linalg.det(matrix)) < 1e-9:
            continue
        w = np.linalg.solve(matrix, [0.0, 0.0, 1.0])
        if w.min() >= 0:
            row = np.zeros(len(directions))
            row[list(triple)] = w
            weights.append(row)
    return np.array(weights)


def screen(model, weights, samples, rows):
    """Estimate optimized enclosing radii by eliminating both center variables."""
    angle = (samples[:, 2] - 0.5) * 2 * np.pi
    c, s = np.cos(angle), np.sin(angle)
    rot = np.stack((c, -s, s, c), axis=1).reshape(-1, 2, 2)
    ideal = model.state.placements
    error = np.empty_like(rows)
    error[:, :, :2] = (rows[:, :, :2] - (samples[:, None, :2] - 0.5) * MICRO) @ rot.transpose(
        0, 2, 1
    ) - ideal[:, :2]
    error[:, :, 2] = (rows[:, :, 2] - ideal[:, 2] + angle[:, None] + np.pi) % (2 * np.pi) - np.pi
    h = (
        np.einsum("ijk,jk->ij", error[:, model.wall_ids], model.wall_grad) / MICRO
        + model.wall_error
    )
    return model.state.radius + MICRO * np.max(h @ weights.T, axis=1)


def make_model():
    state = read_state(INITIAL)
    pairs = contacts(state.placements, 0.0001)
    return Lattice(state, pairs, 0, caps=np.full(pairs.count, CAP))


def search(out, config, best):
    wall, cpu = time.perf_counter(), time.process_time()
    model = make_model()
    weights = dual_bounds(model)
    counts = Counter()
    with (out / "grid.jsonl").open("w") as log:
        for offset in range(0, TRIALS, BATCH):
            if time.perf_counter() - wall >= config["budget_s"]:
                break
            samples = phase_batch(config["seed"], offset, BATCH)
            hit, rows = project(model, samples, config["ceiling"])
            counts["attempted"] += BATCH
            counts["assignments"] += len(hit)
            if len(hit):
                estimates = screen(model, weights, samples[hit], rows)
                for idx in np.argsort(estimates):
                    if estimates[idx] >= best + 1e-10:
                        break
                    trial = rows[idx]
                    area = ContactPatches(trial, model.pairs, 1e-7).areas(trial)
                    if max(area) > MICRO:
                        counts["area_rejected"] += 1
                        continue
                    r = min_enclosing_circle(trial[:, :2], trial[:, 2])[2]
                    if r >= best - 1e-12:
                        counts["radius_rejected"] += 1
                        continue
                    best = checkpoint(
                        out,
                        trial,
                        best,
                        counts,
                        log,
                        {
                            "phase": offset + int(hit[idx]),
                            "prediction": float(estimates[idx]),
                            "area_max": float(max(area)),
                        },
                    )
            if offset % (8 * BATCH) == 0:
                write_report(
                    out / "progress.json",
                    {"best": best, "counts": counts, "wall_s": time.perf_counter() - wall},
                )
    return {
        "counts": counts,
        "best_official_radius": best,
        "search_wall_s": time.perf_counter() - wall,
        "search_cpu_s": time.process_time() - cpu,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=int, choices=[1211, 1212])
    parser.add_argument("arm", choices=["tight", "wide"])
    parser.add_argument("--run-id")
    args = parser.parse_args()
    out = Path("experiments/runs") / (args.run_id or f"r12c_{args.arm}_s{args.seed}")
    config = {
        "budget_s": 480,
        "threads": THREAD_ENV,
        "seed": args.seed,
        "ceiling": 0.76 if args.arm == "tight" else 1.04,
        "max_phases": TRIALS,
        "batch": BATCH,
        "initial": str(INITIAL),
        "initial_sha256": sha256_file(INITIAL),
        "target": CAP,
        "repair_phases": REPAIR_PHASES,
    }
    files = [
        Path("experiments") / p
        for p in (
            "r12_search.py",
            "r12_phases.cpp",
            "r12_phases.py",
            "grid_csp.cpp",
            "r8_joint.py",
            "r8_grid.py",
            "r7_contacts.py",
            "r6_area.py",
            "r5_area.py",
        )
    ]
    begin(
        out,
        BASE,
        config,
        "Canonical orientation and projected wall search",
        "Coordinated canonical rounding with a movable enclosing center improves the accepted file",
        files,
    )
    source = score_file(BASE)
    assert source.valid
    result = search(out, config, source.score) | {"source_official_radius": source.score}
    write_report(out / "search.json", result)
    verified = verify(out, result)
    write_report(out / "result.json", verified)
    print(json.dumps(verified, indent=2))


if __name__ == "__main__":
    main()
