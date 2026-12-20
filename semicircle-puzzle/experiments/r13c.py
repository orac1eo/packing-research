"""Contact assignment with movable-center lower bounds inside the search tree."""

from __future__ import annotations

import argparse
import ctypes
import json
import os
import subprocess
import time
from collections import Counter
from functools import lru_cache
from pathlib import Path

import numpy as np
from r5_area import THREAD_ENV, write_report
from r6_area import verify
from r7_contacts import begin, checkpoint
from r12_phases import checked
from r12_search import INITIAL, dual_bounds, make_model, phase_batch, screen

from semipack.caps import ContactPatches
from semipack.geometry import min_enclosing_circle
from semipack.io import sha256_file
from semipack.official import score_file

BASE = Path("solutions/round12_official.json")
CPP = Path("experiments/r13c.cpp")
BLOCK = 4096
NODES = 192
THRESHOLD = 0.554
CEILINGS = {1301: 0.84, 1302: 0.975}


@lru_cache(maxsize=1)
def kernel():
    target = Path(".cache/semipack") / ("center_" + sha256_file(CPP)[:16] + ".so")
    target.parent.mkdir(parents=True, exist_ok=True)
    if not target.exists():
        tmp = target.with_suffix(f".{os.getpid()}.tmp")
        subprocess.run(
            ["c++", "-O3", "-mavx2", "-mpopcnt", "-std=c++17", "-shared", "-fPIC", CPP, "-o", tmp],
            check=True,
        )
        tmp.replace(target)
    f = ctypes.CDLL(str(target.resolve())).project
    d = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    i = np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS")
    l64 = np.ctypeslib.ndpointer(np.int64, flags="C_CONTIGUOUS")
    n, r = ctypes.c_int, ctypes.c_double
    f.argtypes = [n, d, d, i, d, d, d, i, d, d, n, d, n, r, r, i, d, l64]
    f.restype = n
    return f


def project(model, weights, phases, ceiling, threshold=THRESHOLD):
    n = len(phases)
    poses = np.empty((n, 15, 3))
    hit = np.empty(n, dtype=np.int32)
    stats = np.zeros(3, dtype=np.int64)
    edges = checked(model.edges, (30, 2), np.int32)
    ids = checked(model.wall_ids, (11,), np.int32)
    if edges.min() < 0 or edges.max() >= 15 or ids.min() < 0 or ids.max() >= 15:
        raise ValueError("Invalid body index")
    if np.bincount(edges.ravel()).max() > 15 or not len(weights):
        raise ValueError("Invalid contact graph or missing dual weights")
    size = kernel()(
        n,
        checked(phases, (n, 3)),
        checked(model.state.placements, (15, 3)),
        edges,
        checked(model.left, (30, 3)),
        checked(model.right, (30, 3)),
        checked(model.limit, (30,)),
        ids,
        checked(model.wall_grad, (11, 3)),
        checked(model.wall_error, (11,)),
        len(weights),
        checked(weights, (len(weights), 11)),
        NODES,
        ceiling,
        threshold,
        hit,
        poses,
        stats,
    )
    return hit[:size], poses[:size], stats.tolist()


def samples(seed, offset):
    phases = np.random.default_rng([seed, offset]).random((BLOCK, 3))
    if offset == 0:
        # Stratify all signs of quarter-turn rotations of the current winner.
        index = 2215945
        ref = phase_batch(1212, index // 8192 * 8192, 8192)[index % 8192]
        phases[:, 2] = (ref[2] + (np.arange(BLOCK) % 4) * 0.25 + (phases[:, 2] - 0.5) * 2e-6) % 1
        phases[0] = ref
    return phases


def search(out, seed, best):
    start, cpu = time.perf_counter(), time.process_time()
    model = make_model()
    weights = dual_bounds(model)
    counts = Counter()
    seen = set()
    with (out / "grid.jsonl").open("w") as log:
        for offset in range(0, 2**28, BLOCK):
            if time.perf_counter() - start > 419.5:
                break
            phases = samples(seed, offset)
            hit, poses, stats = project(model, weights, phases, CEILINGS[seed])
            counts.update(dict(zip(["visited", "leaves", "node_limited"], stats, strict=True)))
            counts["attempted"] += BLOCK
            counts["shortlisted"] += len(hit)
            if len(hit):
                estimates = screen(model, weights, phases[hit], poses)
                for index in np.argsort(estimates):
                    if estimates[index] >= best + 1e-10:
                        break
                    trial = poses[index]
                    if trial.tobytes() in seen:
                        continue
                    seen.add(trial.tobytes())
                    area = ContactPatches(trial, model.pairs, 1e-7).areas(trial)
                    if max(area) > 1e-6:
                        counts["area_rejected"] += 1
                        continue
                    radius = min_enclosing_circle(trial[:, :2], trial[:, 2])[2]
                    if radius >= best - 1e-12:
                        counts["radius_rejected"] += 1
                        continue
                    details = {
                        "phase": int(hit[index]) + offset,
                        "prediction": float(estimates[index]),
                        "area_max": float(max(area)),
                    }
                    best = checkpoint(out, trial, best, counts, log, details)
                    print(seed, best, details, flush=True)
            if offset % (32 * BLOCK) == 0:
                write_report(
                    out / "progress.json",
                    {"counts": counts, "best": best, "wall_s": time.perf_counter() - start},
                )
    return {
        "counts": counts,
        "best_official_radius": best,
        "search_wall_s": time.perf_counter() - start,
        "search_cpu_s": time.process_time() - cpu,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=int, choices=CEILINGS)
    parser.add_argument("--run-id")
    args = parser.parse_args()
    seed = args.seed
    out = Path("experiments/runs") / (args.run_id or f"r13c_s{seed}")
    config = {
        "seed": seed,
        "budget_s": 420,
        "threads": THREAD_ENV,
        "node_budget": NODES,
        "ceiling": CEILINGS[seed],
        "radius_error_limit_micro": THRESHOLD,
        "batch": BLOCK,
        "initial": str(INITIAL),
        "initial_sha256": sha256_file(INITIAL),
        "mode": "First batch near round 12 winner and quarter turns, then random global phases",
    }
    files = [
        CPP,
        *(
            Path("experiments") / (name + ".py")
            for name in (
                "r13c",
                "r12_phases",
                "r12_search",
                "r8_grid",
                "r8_joint",
                "r7_contacts",
                "r6_area",
                "r5_area",
            )
        ),
    ]
    begin(
        out,
        BASE,
        config,
        "Dual wall bounds inside assignment search",
        "Eliminating the enclosing center during branching improves the round 12 incumbent",
        files,
    )
    source = score_file(BASE)
    assert source.valid
    result = search(out, seed, source.score) | {"source_official_radius": source.score}
    write_report(out / "search.json", result)
    report = verify(out, result)
    write_report(out / "result.json", report)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
