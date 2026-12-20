"""Condition low-mode continuation on a five-body integer compatibility profile."""

from __future__ import annotations

import argparse
import ctypes
import json
import os
import subprocess
import time
from collections import Counter
from pathlib import Path

from r5_area import THREAD_ENV, State, write_report
from r6_area import verify
from r7_contacts import begin, checkpoint
from r8_grid import Lattice
from r12_search import CAP, INITIAL, MICRO, dual_bounds, make_model, screen
from r13c import BASE, project

# isort: split
import numpy as np

from semipack.caps import ContactPatches
from semipack.geometry import min_enclosing_circle
from semipack.io import sha256_file
from semipack.official import score_file

CPP = Path("experiments/r14c.cpp")
STRESS = Path("experiments/r13c_stress.json")
BATCH = 8192
TURN = 6283185
KEEP = 8192
ARMS = {1421: (0.455, 0.865), 1422: (0.535, 0.99)}


def priorities(model, radius):
    data = json.loads(STRESS.read_text())
    rows = []
    for z in [0, 1, 3, 8, 9]:
        assert model.wall_ids[z] == [1, 1, 2, 8, 11][len(rows)]
        rows.append([*model.wall_grad[z, :2], 0.0, radius, data["weights"][30 + z]])
    for i, j in [(8, 1), (11, 1), (9, 1), (8, 9), (11, 9), (2, 9)]:
        k = data["pairs"].index(sorted((i, j)))
        l, r = model.left[k], model.right[k]
        n = l if i < j else r
        dt = (l if min(i, j) == 9 else r)[2] if 9 in (i, j) else 0
        scale = np.linalg.norm(n[:2])
        rows.append([*n[:2] / scale, dt / scale, model.limit[k] / scale, data["weights"][k]])
    return np.ascontiguousarray(rows, dtype=np.float64)


def shortlist(model, radius, count=TURN):
    target = Path(".cache/semipack") / ("core_" + sha256_file(CPP)[:16] + ".so")
    target.parent.mkdir(parents=True, exist_ok=True)
    if not target.exists():
        tmp = target.with_suffix(f".{os.getpid()}.tmp")
        subprocess.run(
            ["c++", "-O3", "-march=native", "-std=c++17", "-shared", "-fPIC", CPP, "-o", tmp],
            check=True,
        )
        tmp.replace(target)
    f = ctypes.CDLL(str(target.resolve())).profile
    d = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    f.argtypes = [ctypes.c_int, ctypes.c_int, d, d, d]
    f.restype = None
    poses = np.ascontiguousarray(model.state.placements)
    if poses.shape != (15, 3) or not 0 < count <= TURN:
        raise ValueError("Bad frame or angle count")
    rows = priorities(model, radius)
    result = np.zeros((count, 3))
    f(0, count, poses, rows, result)
    cut = np.argsort(result[:, 0])[:KEEP]
    return np.column_stack([cut - 3141592, result[cut]])


def block(model, pool, seed, k):
    rng = np.random.default_rng([seed, k])
    modes = np.array(json.loads(STRESS.read_text())["analytic"]["mode_by_variable"])[:, :2]
    delta = modes @ rng.uniform(-130, 130, 2) * MICRO
    rows = model.state.placements + delta[:-1].reshape(15, 3)
    state = State(rows, model.state.center, model.state.radius + delta[-1])
    m = Lattice(state, model.pairs, 0, caps=np.full(model.pairs.count, CAP))
    indices = (rng.random(BATCH) ** 1.65 * len(pool)).astype(int)
    anchors = pool[indices]
    angle = (rows[1, 2] - anchors[:, 0] * MICRO + np.pi) % (2 * np.pi) - np.pi
    angle += rng.uniform(-0.45, 0.45, BATCH) * MICRO
    c, s = np.cos(angle), np.sin(angle)
    center = rows[1, :2] / MICRO + anchors[:, 2:] + rng.uniform(-0.29, 0.29, (BATCH, 2))
    u, v = center.T
    phases = np.column_stack(
        [(0.5 - c * u - s * v) % 1, (0.5 + s * u - c * v) % 1, angle / (2 * np.pi) + 0.5]
    )
    return m, phases


def search(out, seed, best):
    wall, cpu = time.perf_counter(), time.process_time()
    model = make_model()
    radius, ceiling = ARMS[seed]
    pool = shortlist(model, radius)
    if pool[-1, 1] >= 100:
        raise RuntimeError("Insufficient anchors")
    np.save(out / "pool.npy", pool)
    setup = time.perf_counter() - wall
    counts = Counter()
    counts["orientations"] = TURN
    print(seed, "anchors", pool[0], pool[-1], setup, flush=True)
    floor = best
    with (out / "grid.jsonl").open("w") as log:
        for k in range(8192):
            if time.perf_counter() - wall >= 479.5:
                break
            m, phases = block(model, pool, seed, k)
            weights = dual_bounds(m)
            hit, trials, stats = project(m, weights, phases, ceiling, threshold=0.695)
            counts.update(dict(zip(("nodes", "leaves", "node_limited"), stats, strict=True)))
            counts["phases"] += BATCH
            counts["predictions"] += len(hit)
            if len(hit):
                estimates = screen(m, weights, phases[hit], trials)
                floor = min(floor, float(min(estimates)))
                for idx in np.argsort(estimates):
                    if estimates[idx] >= best + 1e-10:
                        break
                    trial = trials[idx]
                    areas = ContactPatches(trial, m.pairs, 1e-7).areas(trial)
                    if max(areas) > MICRO:
                        counts["area_rejected"] += 1
                        continue
                    if min_enclosing_circle(trial[:, :2], trial[:, 2])[2] >= best - 1e-12:
                        counts["radius_rejected"] += 1
                        continue
                    best = checkpoint(
                        out,
                        trial,
                        best,
                        counts,
                        log,
                        {
                            "block": k,
                            "index": int(hit[idx]),
                            "prediction": float(estimates[idx]),
                            "area_max": float(max(areas)),
                        },
                    )
                    print(seed, best, k, flush=True)
            if k % 8 == 0:
                write_report(
                    out / "progress.json",
                    {
                        "best": best,
                        "counts": counts,
                        "floor": floor,
                        "wall_s": time.perf_counter() - wall,
                    },
                )
    return {
        "best_official_radius": best,
        "counts": counts,
        "setup_s": setup,
        "search_wall_s": time.perf_counter() - wall,
        "search_cpu_s": time.process_time() - cpu,
        "pool_sha256": sha256_file(out / "pool.npy"),
        "pool_cost_range": [float(pool[0, 1]), float(pool[-1, 1])],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=int, choices=ARMS)
    parser.add_argument("--run-id")
    args = parser.parse_args()
    out = Path("experiments/runs") / (args.run_id or f"r14c_s{args.seed}")
    config = {
        "seed": args.seed,
        "budget_s": 480,
        "threads": THREAD_ENV,
        "radii": ARMS[args.seed],
        "orientations": TURN,
        "keep": KEEP,
        "batch": BATCH,
        "initial": str(INITIAL),
        "initial_sha256": sha256_file(INITIAL),
        "max_amplitude_micro": 130,
    }
    sources = [
        CPP,
        STRESS,
        *[
            Path("experiments") / name
            for name in (
                "r14c.py",
                "r13c.cpp",
                "r13c.py",
                "r12_search.py",
                "r8_grid.py",
                "r7_contacts.py",
                "r6_area.py",
                "r5_area.py",
            )
        ],
    ]
    begin(
        out,
        BASE,
        config,
        "Stress profile of five nearly fixed centers",
        "Conditioning on low-loss rotations of the nearly fixed centers improves the accepted grid",
        sources,
    )
    best = score_file(BASE).score
    report = search(out, args.seed, best) | {"source_official_radius": best}
    write_report(out / "search.json", report)
    write_report(out / "result.json", verify(out, report))
    print(report)


if __name__ == "__main__":
    main()
