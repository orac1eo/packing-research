"""Compare independent graphs with reduced contact polygons and grid projection."""

from __future__ import annotations

import argparse
import hashlib
import json
import shlex
import shutil
import sys
import time
from collections import Counter
from pathlib import Path

from _ledger import SCORER_COMMIT, append_row, now_utc, solver_digest
from r5_area import THREAD_ENV, State, record, rounded_phases, write_report
from r6_area import containment_constraints, verify

# isort: split

import numpy as np
from scipy.optimize import linprog
from scipy.stats.qmc import Halton

from semipack.caps import ContactPatches
from semipack.geometry import PairTable, containment, min_enclosing_circle, pair_clearance
from semipack.io import sha256_file, write_candidate
from semipack.official import load_solution, score_file

SOURCES = {
    "b": Path("experiments/runs/r5a_recovery_rank6_s502/candidate.json"),
    "c": Path("solutions/round6_official.json"),
}
UNIT = 1e-6
CAP = 0.996e-6
CONFIG = {
    "budget_s": 300,
    "continuous_s": 95,
    "max_steps": 350,
    "area_cap": CAP,
    "fd": 2e-9,
    "max_trust": 80e-6,
    "grid_buffers": [0.20, 0.32, 0.48, 0.65],
    "halton_batch": 4096,
    "max_phases": 4_194_304,
    "threads": THREAD_ENV,
}


def contacts(rows: np.ndarray, reach: float) -> PairTable:
    pairs = PairTable.upper(len(rows))
    near = pair_clearance(rows[:, :2], rows[:, 2], pairs) < reach
    return PairTable(pairs.i[near], pairs.j[near])


def linear_step(state, areas, gradient, trust, buffer=0.0):
    """Penalize linearized area excess in equivalent units of penetration."""
    n = state.placements.size
    m = len(areas)
    g = gradient.reshape(m, n)
    scale = np.maximum(np.linalg.norm(g, axis=1), 0.001)
    rho, jac = containment_constraints(state, trust)
    a = np.pad(g / scale[:, None], ((0, 0), (0, 3)))
    rhs = (CAP - 2e-13 - areas) / (UNIT * scale) - buffer
    # Only the step of the first body is fixed. The enclosing center is free.
    limits = [(0, 0)] * 3 + [(-trust / UNIT, trust / UNIT)] * n + [(0, None)] * m
    fit = linprog(
        np.r_[np.zeros(n + 2), 1.0, np.full(m, 2.0)],
        A_ub=np.vstack((np.hstack((a, -np.eye(m))), np.pad(jac, ((0, 0), (0, m))))),
        b_ub=np.r_[rhs, (state.radius - rho) / UNIT],
        bounds=limits,
        method="highs-ds",
    )
    if not fit.success:
        raise RuntimeError(fit.message)
    return fit.x[: n + 3] * UNIT, scale


def move(state, step):
    rows = state.placements + step[:-3].reshape((-1, 3))
    center = state.center + step[-3:-1]
    radius = float(containment(rows[:, :2], rows[:, 2], center).max())
    return State(rows, center, radius)


def continuous(start, out, deadline):
    state = start
    trust = 15e-6
    best = None
    with (out / "continuous.jsonl").open("w") as log:
        for k in range(CONFIG["max_steps"]):
            if time.perf_counter() >= deadline or trust < 1e-11:
                break
            rows = state.placements
            pairs = contacts(rows, 5 * trust + 1e-7)
            patch = ContactPatches(rows, pairs, 5 * trust + 1e-7)
            areas = patch.areas(rows)
            gradient = patch.jacobian(rows, pairs, CONFIG["fd"])
            step, scale = linear_step(state, areas, gradient, trust)

            # Use the same normalization on both sides of the merit comparison.
            def violation(a, scale=scale):
                return 2 * np.maximum(0, (a - CAP) / scale).sum()

            before = state.radius + violation(areas)
            accepted = False
            for fraction in (1.0, 0.5, 0.25, 0.125, 0.0625, 0.03125):
                trial = move(state, fraction * step)
                actual = patch.areas(trial.placements)
                if trial.radius + violation(actual) < before - 1e-13:
                    accepted = True
                    state = trial
                    areas = actual
                    break
            record(
                log,
                {
                    "k": k,
                    "trust": trust,
                    "radius": state.radius,
                    "accepted": accepted,
                    "fraction": fraction,
                    "max_area": float(areas.max()),
                },
            )
            if max(areas) <= CAP and (best is None or state.radius < best.radius):
                best = state
            trust = min(CONFIG["max_trust"], trust * (1.5 if fraction >= 0.5 else 0.5))
    # Grid projection can repair a small remaining area violation.
    for label, s in (("last", state), ("feasible", best)):
        if s is not None:
            write_report(
                out / f"{label}.json",
                {
                    "placements": s.placements.tolist(),
                    "center": s.center.tolist(),
                    "radius": s.radius,
                },
            )
    return state


def grid_models(state):
    pairs = contacts(state.placements, 0.0001)
    patch = ContactPatches(state.placements, pairs, 0.0001)
    area = patch.areas(state.placements)
    grad = patch.jacobian(state.placements, pairs, CONFIG["fd"])
    for buffer in CONFIG["grid_buffers"]:
        step, _ = linear_step(state, area, grad, 4e-6, buffer)
        s = move(state, step)
        a = patch.areas(s.placements)
        g = patch.jacobian(s.placements, pairs, CONFIG["fd"])
        yield s, a, g.reshape(len(a), -1)


def checkpoint(out, rows, best, counts, log, details):
    path = out / "incumbents" / f"{counts['checked']:04d}.json"
    digest = write_candidate(
        path, [dict(zip(("x", "y", "theta"), map(float, r), strict=True)) for r in rows]
    )
    result = score_file(path)
    counts["checked"] += 1
    record(
        log,
        details
        | {
            "file": path.name,
            "sha256": digest,
            "score": result.score,
            "valid": result.valid,
            "mec": result.mec,
            "errors": result.errors,
        },
    )
    if result.valid and result.score < best:
        shutil.copyfile(path, out / "candidate.json")
        counts["improved"] += 1
        return result.score
    return best


def grid(state, out, best, deadline):
    models = list(grid_models(state))
    phases = Halton(3, scramble=False)
    counts = Counter()
    batch = CONFIG["halton_batch"]
    with (out / "grid.jsonl").open("w") as log:
        for offset in range(0, CONFIG["max_phases"], batch):
            if time.perf_counter() >= deadline:
                break
            sample = phases.random(batch)
            for arm, (s, a, g) in enumerate(models):
                rounded, error = rounded_phases(s, sample)
                estimate = error.reshape(batch, -1) @ g.T + a
                eligible = np.flatnonzero(estimate.max(axis=1) < CAP + 1e-11)
                counts[f"eligible_{arm}"] += len(eligible)
                counts["rounded"] += batch
                for index in eligible:
                    if time.perf_counter() >= deadline:
                        return best, counts
                    rows = rounded[index]
                    r = min_enclosing_circle(rows[:, :2], rows[:, 2])[2]
                    if r >= best - 1e-12:
                        continue
                    pairs = contacts(rows, 1e-6)
                    actual = ContactPatches(rows, pairs, 1e-9).areas(rows)
                    if max(actual) > CAP:
                        counts["over_cap"] += 1
                        continue
                    best = checkpoint(
                        out,
                        rows,
                        best,
                        counts,
                        log,
                        {"arm": arm, "phase": offset + int(index), "max_area": float(max(actual))},
                    )
            if offset % (16 * batch) == 0:
                write_report(out / "progress.json", {"counts": counts, "best": best})
    return best, counts


def begin(out, source, config, method, hypothesis, files):
    out.mkdir()
    manifest = {
        "run_id": out.name,
        "created_utc": now_utc(),
        "method": method,
        "hypothesis": hypothesis,
        "command": shlex.join([".venv/bin/python", *sys.argv]),
        "source": str(source),
        "source_sha256": sha256_file(source),
        "scorer_commit": SCORER_COMMIT,
        "solver_revision": solver_digest(),
        "scripts": {str(p): sha256_file(p) for p in files},
        "config": config,
        "config_sha256": hashlib.sha256(json.dumps(config, sort_keys=True).encode()).hexdigest(),
    }
    write_report(out / "manifest.json", manifest)
    (out / "incumbents").mkdir()
    shutil.copyfile(source, out / "candidate.json")
    return manifest


def finish(out, manifest, report):
    write_report(out / "search.json", report)
    verified = verify(out, report)
    write_report(out / "result.json", verified)
    append_row(
        **{
            k: manifest[k]
            for k in (
                "run_id",
                "method",
                "hypothesis",
                "config_sha256",
                "solver_revision",
                "scorer_commit",
            )
        },
        timestamp_utc=now_utc(),
        seed="deterministic",
        budget_s=manifest["config"]["budget_s"],
        wall_s=report["search_wall_s"],
        cpu_s=report["search_cpu_s"],
        best_official_radius=verified["official"]["score"],
        valid=verified["official"]["valid"],
        strict_shape_status=verified["strict_shape_status"],
        candidate_sha256=verified["candidate_sha256"],
        status=verified["run_status"],
        notes="Local scorer and dense independent audit. See result.json.",
    )
    print(json.dumps(verified, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("arm", choices=SOURCES)
    parser.add_argument("--run-id")
    args = parser.parse_args()
    source = SOURCES[args.arm]
    out = Path("experiments/runs") / (args.run_id or f"r7{args.arm}_contacts")
    manifest = begin(
        out,
        source,
        CONFIG,
        "Patch SLP and buffered Halton projection",
        "Direct contact optimization improves the independent " + args.arm + " input",
        [Path(__file__), Path("experiments/r6_area.py"), Path("experiments/r5_area.py")],
    )
    base = score_file(source)
    assert base.valid
    start = State(
        np.array([[s.x, s.y, s.theta] for s in load_solution(source)]),
        np.array(base.mec[:2]),
        base.score,
    )
    wall, cpu = time.perf_counter(), time.process_time()
    state = continuous(start, out, wall + CONFIG["continuous_s"])
    elapsed = time.perf_counter() - wall
    best, counts = grid(state, out, base.score, wall + CONFIG["budget_s"])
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
