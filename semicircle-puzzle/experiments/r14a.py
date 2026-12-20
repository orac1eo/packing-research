"""Compare restored soft-mode perturbations on matched rigid phases."""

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
from r8_joint import walls
from r12_search import CAP, INITIAL, MICRO, dual_bounds, make_model, screen
from r13c import BASE, project

# isort: split
import numpy as np

from semipack.caps import ContactPatches
from semipack.geometry import min_enclosing_circle
from semipack.io import round_placements, serialize, sha256_file
from semipack.official import score_file

MODES = Path("experiments/r13c_stress.json")
CPP = Path("experiments/r14a_bank.cpp")
BATCH = 32768
TURN = 6283185
SLACK = 0.70
CEILING = 0.97
POOL = 98304


def rank(model, anchor):
    target = Path(".cache/semipack") / ("bank_" + sha256_file(CPP)[:16] + ".so")
    target.parent.mkdir(parents=True, exist_ok=True)
    if not target.exists():
        tmp = target.with_suffix(f".{os.getpid()}.tmp")
        subprocess.run(["c++", "-O3", "-std=c++17", "-shared", "-fPIC", CPP, "-o", tmp], check=True)
        tmp.replace(target)
    func = ctypes.CDLL(str(target.resolve())).rank_frames
    d = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    func.argtypes = [d, ctypes.c_int, ctypes.c_double, d]
    func.restype = None
    poses = np.ascontiguousarray(model.state.placements)
    if poses.shape != (15, 3):
        raise ValueError("Expected 15 poses")
    scores = np.empty(TURN)
    func(poses, TURN, anchor, scores)
    indices = np.argpartition(scores, POOL)[:POOL]
    return np.sort(indices), float(max(scores[indices]))


def phases(model, anchor, bank, seed, block):
    """Keep control phases in the same frame. Their only difference is angle selection."""
    rng = np.random.default_rng([seed, block, 1])
    phase = rng.random((BATCH, 3))
    ids = rng.choice(bank, size=BATCH)
    ids[: BATCH // 4] = rng.integers(TURN, size=BATCH // 4)
    one = model.state.placements[1]
    angle = (one[2] - (ids - TURN // 2) * MICRO + np.pi) % (2 * np.pi) - np.pi
    phase[:, 2] = angle / (2 * np.pi) + 0.5
    c, s = np.cos(angle), np.sin(angle)
    x = one[0] / MICRO + anchor + (phase[:, 0] - 0.5) * 0.40
    y = one[1] / MICRO + (phase[:, 1] - 0.5) * 1.1
    phase[:, 0] = (0.5 - c * x - s * y) % 1
    phase[:, 1] = (0.5 + s * x - c * y) % 1
    return phase


def mode_basis():
    data = json.loads(MODES.read_text())
    if data["input_sha256"] != sha256_file(INITIAL):
        raise ValueError("The stress basis is for a different state")
    return np.array(data["analytic"]["mode_by_variable"])


def restore(model, basis, target):
    """Newton correction in the normal space, with four tangent coordinates held fixed."""
    initial = model.state
    original = np.r_[initial.placements.ravel(), initial.radius]
    v = original + basis @ target
    for iteration in range(8):
        rows = v[:45].reshape(15, 3)
        state = State(rows, initial.center, v[-1])
        patch = ContactPatches(rows, model.pairs, 1e-7)
        area = patch.areas(rows)
        rho, w = walls(state)
        jac = patch.jacobian(rows, model.pairs, 1e-9).reshape(30, 45)
        scale = np.linalg.norm(jac, axis=1)
        residual = np.r_[
            (area - CAP) / scale,
            rho - state.radius,
            v[5] - original[5],
            basis.T @ (v - original) - target,
        ]
        if max(abs(residual)) < 1e-12 and max(abs(area - CAP)) < 1e-13:
            return Lattice(state, model.pairs, 0, caps=np.full(len(area), CAP)), iteration
        A = np.vstack(
            [
                np.pad(jac / scale[:, None], ((0, 0), (0, 1))),
                w[:, [*range(45), 47]],
                np.eye(46)[5],
                basis.T,
            ]
        )
        v -= np.linalg.solve(A, residual)
    return None, 8


def displacement(seed, block, modes):
    rng = np.random.default_rng([seed, block])
    coef = np.zeros(4)
    coef[:2] = rng.uniform(-1, 1, 2) * [410, 195] + [175, 55]
    if modes == 3:
        coef[2] = rng.uniform(-6, 6)
    return coef * MICRO


def run(out, config, best, replay=False):
    start, cpu = time.perf_counter(), time.process_time()
    seed, mode = config["seed"], config["modes"]
    base = make_model()
    basis = mode_basis()
    bank, cut = rank(base, config["anchor"])
    counts = Counter()
    if replay:
        for line in (out / "grid.jsonl").read_text().splitlines():
            row = json.loads(line)
            k, j = row["block"], row["index"]
            sample = phases(base, config["anchor"], bank, seed, k)[j : j + 1]
            model, _ = restore(base, basis, displacement(seed, k, mode))
            _, poses, _ = project(model, dual_bounds(model), sample, CEILING, SLACK)
            records = [dict(zip(("x", "y", "theta"), map(float, r), strict=True)) for r in poses[0]]
            path = out / "incumbents" / row["file"]
            if (
                serialize(round_placements(records)) != path.read_text()
                or sha256_file(path) != row["sha256"]
            ):
                raise ValueError("Replay mismatch")
            print(path, "reproduced")
        return
    with (out / "grid.jsonl").open("w") as log, (out / "blocks.jsonl").open("w") as diag:
        for k in range(4096):
            if time.perf_counter() - start >= config["budget_s"] - 0.45:
                break
            coeff = displacement(seed, k, mode)
            model, steps = restore(base, basis, coeff)
            block = {"block": k, "coefficients": coeff.tolist(), "iterations": steps}
            if model is None:
                counts["unrestored"] += 1
            else:
                sample = phases(base, config["anchor"], bank, seed, k)
                weights = dual_bounds(model)
                hit, poses, stats = project(model, weights, sample, CEILING, SLACK)
                est = screen(model, weights, sample[hit], poses) if len(hit) else []
                counts["phases"] += BATCH
                counts["leaves"] += stats[1]
                counts["node_limited"] += stats[2]
                block.update(
                    radius=model.state.radius, phases=BATCH, shortlisted=len(hit), scores=[]
                )
                for idx in np.argsort(est):
                    trial = poses[idx]
                    area = max(ContactPatches(trial, model.pairs, 1e-7).areas(trial))
                    group = "uniform" if hit[idx] < BATCH // 4 else "ranked"
                    counts[group + "_hits"] += 1
                    if area > MICRO:
                        counts[group + "_area_rejected"] += 1
                        continue
                    block["scores"].append([group, int(hit[idx]), float(est[idx])])
                    if est[idx] >= best + 1e-10:
                        continue
                    radius = min_enclosing_circle(trial[:, :2], trial[:, 2])[2]
                    if radius >= best - 1e-12:
                        continue
                    details = {
                        "block": k,
                        "index": int(hit[idx]),
                        "group": group,
                        "estimate": float(est[idx]),
                        "area": float(area),
                    }
                    best = checkpoint(out, trial, best, counts, log, details)
                    print(out.name, best, details, flush=True)
            print(json.dumps(block), file=diag, flush=True)
            if k % 8 == 0:
                write_report(out / "progress.json", {"best": best, "counts": counts, "block": k})
    return {
        "counts": counts,
        "cutoff": cut,
        "best_official_radius": best,
        "search_wall_s": time.perf_counter() - start,
        "search_cpu_s": time.process_time() - cpu,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=int, choices=(1401, 1402))
    parser.add_argument("modes", type=int, choices=(2, 3))
    parser.add_argument("--run-id")
    parser.add_argument("--replay", action="store_true")
    args = parser.parse_args()
    out = Path("experiments/runs") / (args.run_id or f"r14a_m{args.modes}_s{args.seed}")
    config = {
        "seed": args.seed,
        "modes": args.modes,
        "anchor": 0.38 if args.seed == 1401 else 0.49,
        "budget_s": 480,
        "threads": THREAD_ENV,
        "batch": BATCH,
        "ceiling": CEILING,
        "threshold_micro": SLACK,
        "pool": POOL,
        "uniform_fraction": 0.25,
        "initial": str(INITIAL),
        "initial_sha256": sha256_file(INITIAL),
    }
    if args.replay:
        run(out, json.loads((out / "manifest.json").read_text())["config"], 0, True)
        return
    files = [
        CPP,
        MODES,
        *[
            Path("experiments") / p
            for p in (
                "r14a.py",
                "r13c.cpp",
                "r13c.py",
                "r12_search.py",
                "r8_grid.py",
                "r8_joint.py",
                "r7_contacts.py",
                "r6_area.py",
            )
        ],
    ]
    begin(
        out,
        BASE,
        config,
        "Newton restoration and static subassembly ranking",
        "Two softest modes improve the viable assignment rate relative to three modes on matched phases",
        files,
    )
    source = score_file(BASE).score
    report = run(out, config, source) | {"source_official_radius": source}
    write_report(out / "search.json", report)
    write_report(out / "result.json", verify(out, report))
    print(out.name, report, flush=True)


if __name__ == "__main__":
    main()
