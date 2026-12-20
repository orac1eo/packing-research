"""Search contact-preserving displacements in the frame of the doubly supported body."""

from __future__ import annotations

import argparse
import json
import time
from collections import Counter
from pathlib import Path

from r5_area import THREAD_ENV, State, write_report
from r6_area import verify
from r7_contacts import begin, checkpoint
from r8_grid import Lattice
from r12_search import CAP, INITIAL, MICRO, dual_bounds, make_model, project, screen

# isort: split
import numpy as np

from semipack.caps import ContactPatches
from semipack.geometry import min_enclosing_circle
from semipack.io import sha256_file
from semipack.official import score_file

BASE = Path("solutions/round12_official.json")
BATCH = 16384
BLOCKS = 1024
TURN = 6283185
CEILING = 0.905


def tangent(model):
    """Use the center frame. Keep the double wall angle and one flat pair parallel."""
    matrix = np.zeros((len(model.edges) + len(model.wall_ids) + 2, 46))
    for row, (i, j), a, b in zip(matrix, model.edges, model.left, model.right):
        row[3 * i : 3 * i + 3] = a
        row[3 * j : 3 * j + 3] = b
    for row, i, g in zip(matrix[len(model.edges) :], model.wall_ids, model.wall_grad):
        row[3 * i : 3 * i + 3] = g
        row[-1] = -1
    matrix[-2, 5] = 1
    matrix[-1, 2] = 1
    matrix[-1, 11] = -1
    matrix /= np.linalg.norm(matrix, axis=1, keepdims=True)
    _, singular, v = np.linalg.svd(matrix)
    if singular[-1] < 1e-9:
        raise ValueError("Dependent contact constraints")
    return v[len(matrix) :].T


def block(model, basis, config, index):
    seed = config["seed"]
    rng = np.random.default_rng([seed, index])
    samples = rng.random((BATCH, 3))
    if config["arm"] == "control":
        return model, samples
    # Gauge fixing costs one rotation. The remaining three columns change shape.
    delta = basis @ rng.normal(size=basis.shape[1])
    delta *= rng.uniform(1.0, 9.0) * MICRO / np.abs(delta).max()
    poses = model.state.placements + delta[:-1].reshape(15, 3)
    state = State(poses, model.state.center, model.state.radius + delta[-1])
    variant = Lattice(state, model.pairs, 0, caps=np.full(len(model.edges), CAP))
    # Coprime stride sweeps the distinct microradian representatives without replacement.
    k = (np.arange(BATCH) + index * BATCH) * 3883223 + seed * 4349
    anchor = (k % TURN - TURN // 2) * MICRO
    angle = (poses[1, 2] - anchor + np.pi) % (2 * np.pi) - np.pi
    c, s = np.cos(angle), np.sin(angle)
    samples[:, 2] = angle / (2 * np.pi) + 0.5
    # A narrow radial residual and wider tangential residual at the anchored body.
    dx = samples[:, 0] * 0.40 + 0.14
    dy = samples[:, 1] * 1.22 - 0.61
    x, y = poses[1, :2] / MICRO
    samples[:, 0] = (0.5 - c * (x + dx) - s * (y + dy)) % 1
    samples[:, 1] = (0.5 + s * (x + dx) - c * (y + dy)) % 1
    return variant, samples


def replay(out):
    from semipack.io import round_placements, serialize

    config = json.loads((out / "manifest.json").read_text())["config"]
    base = make_model()
    basis = tangent(base)
    for line in (out / "grid.jsonl").read_text().splitlines():
        row = json.loads(line)
        m, samples = block(base, basis, config, row["block"])
        idx = row["within"]
        _, trial = project(m, samples[idx : idx + 1], CEILING)
        poses = [dict(zip(("x", "y", "theta"), map(float, r), strict=True)) for r in trial[0]]
        path = out / "incumbents" / row["file"]
        if (
            serialize(round_placements(poses)) != path.read_text()
            or sha256_file(path) != row["sha256"]
        ):
            raise ValueError("Phase mismatch")
        print(out.name, row["file"], "reproduced", row["score"])


def run(out, config, best):
    start, cpu = time.perf_counter(), time.process_time()
    base = make_model()
    basis = tangent(base)
    write_report(out / "tangent.json", {"columns": basis.tolist()})
    counts = Counter()
    with (out / "grid.jsonl").open("w") as log:
        for k in range(BLOCKS):
            if time.perf_counter() - start >= config["budget_s"]:
                break
            model, samples = block(base, basis, config, k)
            hit, rows = project(model, samples, CEILING)
            counts["phases"] += len(samples)
            counts["assignments"] += len(hit)
            if len(hit):
                pred = screen(model, dual_bounds(model), samples[hit], rows)
                for idx in np.argsort(pred):
                    if pred[idx] > best + 1e-10:
                        break
                    trial = rows[idx]
                    area = ContactPatches(trial, model.pairs, 1e-7).areas(trial)
                    if max(area) > MICRO:
                        counts["area_rejected"] += 1
                        continue
                    if min_enclosing_circle(trial[:, :2], trial[:, 2])[2] >= best:
                        continue
                    best = checkpoint(
                        out,
                        trial,
                        best,
                        counts,
                        log,
                        {"block": k, "within": int(hit[idx]), "estimate": float(pred[idx])},
                    )
            if k % 8 == 0:
                write_report(out / "progress.json", {"best": best, "counts": counts})
    return {
        "counts": counts,
        "best_official_radius": best,
        "search_wall_s": time.perf_counter() - start,
        "search_cpu_s": time.process_time() - cpu,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("arm", choices=("control", "flex"))
    parser.add_argument("seed", type=int, choices=(1311, 1312))
    parser.add_argument("--replay", action="store_true")
    parser.add_argument("--run-id")
    args = parser.parse_args()
    out = Path("experiments/runs") / (args.run_id or f"r13d_{args.arm}_s{args.seed}")
    if args.replay:
        replay(out)
        return
    config = {
        "arm": args.arm,
        "seed": args.seed,
        "budget_s": 420,
        "batch": BATCH,
        "blocks": BLOCKS,
        "ceiling": CEILING,
        "target": CAP,
        "initial": str(INITIAL),
        "initial_sha256": sha256_file(INITIAL),
        "threads": THREAD_ENV,
    }
    files = [
        Path("experiments") / p
        for p in (
            "r13d.py",
            "r12_search.py",
            "r12_phases.py",
            "r12_phases.cpp",
            "grid_csp.cpp",
            "r8_grid.py",
            "r7_contacts.py",
            "r6_area.py",
        )
    ]
    begin(
        out,
        BASE,
        config,
        "Anchored tangent search and matched random phase control",
        "A sweep in the double-wall frame with tangent displacements reduces quantization loss",
        files,
    )
    score = score_file(BASE).score
    report = run(out, config, score) | {"source_official_radius": score}
    write_report(out / "search.json", report)
    write_report(out / "result.json", verify(out, report))
    print(out.name, report)
    replay(out)


if __name__ == "__main__":
    main()
