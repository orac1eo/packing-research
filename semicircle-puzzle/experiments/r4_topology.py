#!/usr/bin/env python
"""Round 4B paired basin hopping with verified contact-graph checkpoints."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import shlex
import shutil
import sys
import time
from dataclasses import asdict
from pathlib import Path

import numpy as np
from _ledger import SCORER_COMMIT, now_utc, solver_digest
from check_isomorphism import graph, isomorphic

from semipack.audit import audit_file
from semipack.fast import kernel_name, pair_clearance_c
from semipack.geometry import PairTable, pair_clearance
from semipack.io import read_candidate, sha256_file, state_from_placements, write_candidate
from semipack.model import N_SHAPES, pack, unpack
from semipack.official import score_file
from semipack.relax import soft_relax
from semipack.search import SearchConfig, proxy_radius, strict_candidate

SOURCE = Path("solutions/round1_strict.json")
CONTACT_CUTOFF = 1e-3
GROUP_CUTOFF = 0.03
COMPETITIVE_RADIUS = 2.9495
PROXY_SCREEN = 2.9505
BUDGET_S = 120.0
SEED = 401
THREAD_ENV = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS")
HYPOTHESIS = "Round 4B: contact-group kicks find more distinct competitive graphs than random kicks."
Adjacency = list[list[str | None]]


def write_json(path: Path, data: object) -> None:
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def propose(
    rng: np.random.Generator, state: np.ndarray, pairs: PairTable, cfg: SearchConfig, directed: bool
) -> np.ndarray:
    """Kick two or three shapes, choosing a connected group in the directed variant."""
    points, angles, radius = unpack(state)
    count = int(rng.integers(2, cfg.kick_max_shapes + 1))
    order = rng.permutation(N_SHAPES)
    if directed:
        clearances, *_ = pair_clearance_c(points, angles)
        adjacency = np.full((N_SHAPES, N_SHAPES), np.inf)
        adjacency[pairs.i, pairs.j] = adjacency[pairs.j, pairs.i] = clearances
        group = [int(order[0])]
        for _ in range(count - 1):
            available = order[~np.isin(order, group)]
            nearest = adjacency[np.ix_(group, available)].min(axis=0)
            near = available[nearest <= GROUP_CUTOFF]
            group.append(int(near[0] if near.size else available[nearest.argmin()]))
        indices = group
    else:
        indices = order[:count].tolist()

    moved_points, moved_angles = points.copy(), angles.copy()
    moved_points[indices] += rng.normal(0.0, cfg.kick_sigma, size=(count, 2))
    moved_angles[indices] += rng.normal(0.0, cfg.kick_angle, size=count)
    return pack(moved_points, moved_angles, radius + 0.2)


def validate_checkpoint(out: Path, path: Path, name: str) -> dict[str, object]:
    """Persist the competition CLI result and independent audit for exact file bytes."""
    import subprocess

    proc = subprocess.run(
        [str(Path(sys.executable).with_name("semipack")), "validate", str(path)],
        check=True,
        capture_output=True,
        text=True,
    )
    score = json.loads(proc.stdout)
    score["candidate_sha256"] = sha256_file(path)
    audit = audit_file(path, contact_tol=CONTACT_CUTOFF)
    assert score["score"] == audit["official"]["score"]
    assert audit["exact"]["strict_nonoverlap"]
    write_json(out / f"{name}_score.json", score)
    write_json(out / f"{name}_audit.json", audit)
    return score


def create_manifest(out: Path, method: str, cfg: SearchConfig) -> dict[str, object]:
    """Freeze source hashes, settings, hardware, and the exact command before search."""
    out.mkdir(parents=True, exist_ok=False)
    config = asdict(cfg) | {
        "method": method,
        "min_kick_shapes": 2,
        "contact_cutoff": CONTACT_CUTOFF,
        "directed_group_cutoff": GROUP_CUTOFF,
        "competitive_radius": COMPETITIVE_RADIUS,
        "proxy_screen": PROXY_SCREEN,
        "numerical_threads": 1,
    }
    solver_sha = solver_digest()
    script_sha = sha256_file(Path(__file__))
    manifest = {
        "run_id": out.name,
        "created_utc": now_utc(),
        "hypothesis": HYPOTHESIS,
        "method": method,
        "command": " ".join(
            [*(f"{key}=1" for key in THREAD_ENV), shlex.join([sys.executable, *sys.argv])]
        ),
        "config": config,
        "config_sha256": hashlib.sha256(json.dumps(config, sort_keys=True).encode()).hexdigest(),
        "solver_revision": f"f042664+{script_sha[:12]}",
        "solver_sha256": solver_sha,
        "script_sha256": script_sha,
        "support_sha256": {
            path: sha256_file(Path(path))
            for path in ("experiments/_ledger.py", "experiments/check_isomorphism.py")
        },
        "scorer_commit": SCORER_COMMIT,
        "inputs": {str(SOURCE): sha256_file(SOURCE)},
        "platform": platform.platform(),
        "cpu_count": os.cpu_count(),
        "cpu_affinity_count": len(os.sched_getaffinity(0)),
        "budget": {"wall_s": cfg.budget_s, "processes": 1},
        "kernel": "c",
    }
    write_json(out / "manifest.json", manifest)
    return manifest


def run(out: Path, method: str) -> None:
    cfg = SearchConfig(
        seed=SEED,
        budget_s=BUDGET_S,
        margin=2e-6,
        init=str(SOURCE),
        kick_sigma=0.35,
        kick_angle=0.8,
    )
    manifest = create_manifest(out, method, cfg)
    if kernel_name() != "c":
        raise RuntimeError("This paired pilot requires the compiled geometry kernel")

    source = out / "start.json"
    shutil.copyfile(SOURCE, source)
    source_score = validate_checkpoint(out, source, "start")
    best_score = float(source_score["score"])
    best_path = source
    base_graph, kinds = graph(source, CONTACT_CUTOFF)
    known_graphs: list[Adjacency] = [base_graph]
    graph_records = [{"path": source.name, "step": 0, "score": best_score, "kinds": kinds}]

    pairs = PairTable.upper(N_SHAPES)
    rng = np.random.default_rng(cfg.seed)
    current = best_state = state_from_placements(read_candidate(source))
    current_proxy = best_proxy = proxy_radius(current)
    steps = accepted = polished = screened_strict = competitive = stale = evaluations = 0
    wall_start, cpu_start = time.perf_counter(), time.process_time()
    trial_path = out / "trial.json"

    with (out / "run.log").open("w", encoding="utf-8", buffering=1) as log:
        print(f"Start {best_score:.15f}, {sum(kinds.values())} contact edges", file=log)
        while time.perf_counter() - wall_start < cfg.budget_s:
            steps += 1
            trial = propose(rng, current, pairs, cfg, method == "directed")
            trial, nfev = soft_relax(trial, pairs, cfg.margin, cfg.schedule, cfg.maxiter, backend="c")
            evaluations += nfev
            proxy = proxy_radius(trial)
            # Draw once per step in both methods, even if the move improves.
            if rng.random() < np.exp(min(0.0, (current_proxy - proxy) / cfg.temperature)):
                current, current_proxy = trial, proxy
                accepted += 1
            if proxy < best_proxy - 1e-7:
                best_state, best_proxy, stale = trial, proxy, 0
            else:
                stale += 1
                if stale >= cfg.restart_after:
                    current, current_proxy, stale = best_state, best_proxy, 0
            if steps % 100 == 0:
                elapsed = time.perf_counter() - wall_start
                print(f"{steps=} {elapsed=:.2f} {best_proxy=:.9f} {polished=} {competitive=}", file=log)
            if proxy > PROXY_SCREEN or time.perf_counter() - wall_start >= cfg.budget_s:
                continue

            placements, radius = strict_candidate(trial, pairs, cfg)
            polished += 1
            if radius > COMPETITIVE_RADIUS + 2e-6:
                continue
            write_candidate(trial_path, placements)
            points, angles, _ = unpack(state_from_placements(placements))
            clearance = float(pair_clearance(points, angles, pairs).min())
            if clearance < 0.0:
                trial_path.replace(out / f"non_strict_{steps:05d}.json")
                print(f"{steps=} strict polish failed, clearance {clearance:.3g}", file=log)
                continue
            screened_strict += 1
            official = score_file(trial_path)
            if not official.valid or official.score is None:
                trial_path.replace(out / f"invalid_{steps:05d}.json")
                print(f"{steps=} official score failed, {official.errors}", file=log)
                continue
            if official.score > COMPETITIVE_RADIUS:
                continue
            competitive += 1
            adjacency, kinds = graph(trial_path, CONTACT_CUTOFF)
            known = any(isomorphic(adjacency, other) is not None for other in known_graphs)
            improved = official.score < best_score
            if known and not improved:
                continue

            checkpoint = out / f"checkpoint_{steps:05d}.json"
            trial_path.replace(checkpoint)
            print(
                f"{steps=} official {official.score:.15f} novel graph {not known} "
                f"incumbent {improved} file {checkpoint.name}",
                file=log,
            )
            if not known:
                known_graphs.append(adjacency)
                graph_records.append(
                    {"path": checkpoint.name, "step": steps, "score": official.score, "kinds": kinds}
                )
            if improved:
                best_score, best_path = official.score, checkpoint

    wall_s, cpu_s = time.perf_counter() - wall_start, time.process_time() - cpu_start
    trial_path.unlink(missing_ok=True)
    validation_start, validation_cpu = time.perf_counter(), time.process_time()
    for checkpoint in sorted(out.glob("checkpoint_*.json")):
        validate_checkpoint(out, checkpoint, checkpoint.stem)
    final = out / "candidate.json"
    shutil.copyfile(best_path, final)
    final_score = validate_checkpoint(out, final, "candidate")
    assert final_score["score"] == best_score
    summary = {
        "method": method,
        "steps": steps,
        "accepted": accepted,
        "evaluations": evaluations,
        "polished": polished,
        "strict_screened": screened_strict,
        "competitive_trials": competitive,
        "graphs": graph_records,
        "distinct_competitive_graphs_including_start": len(known_graphs),
        "best_proxy_radius": best_proxy,
        "best_official_radius": best_score,
        "best_from": best_path.name,
        "best_score": final_score,
        "wall_s": wall_s,
        "cpu_s": cpu_s,
        "post_search_validation_wall_s": time.perf_counter() - validation_start,
        "post_search_validation_cpu_s": time.process_time() - validation_cpu,
        "strict_shape_status": "strict",
        "config_sha256": manifest["config_sha256"],
    }
    write_json(out / "summary.json", summary)
    print(
        f"{method}: {steps} moves, {competitive} competitive trials, "
        f"{len(known_graphs)} graphs including start, best {best_score:.15f}"
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("method", choices=("random", "directed"))
    args = parser.parse_args()
    if any(os.environ.get(key) != "1" for key in THREAD_ENV):
        parser.error("Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and BLIS_NUM_THREADS to 1")
    run(Path("experiments/runs") / f"r4b_{args.method}_s{SEED}", args.method)


if __name__ == "__main__":
    main()
