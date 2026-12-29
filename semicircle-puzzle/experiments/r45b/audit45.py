"""Rebuild the exact R41 residual vector on independently generated archived controls."""

import argparse
import json
import shlex
import sys
import time
from pathlib import Path

import numpy as np
from _ledger import SCORER_COMMIT, now_utc, solver_digest
from batch41 import CPP, decode, frames, prepare, solve
from control import rel
from corner import PAIRS_OF_WALLS
from curved import DATA
from paired import CORE, FIXED, RUNS, A, B, sha256_file, write_report
from pilot41 import BASE, BEST, Shell, parameters
from recover40 import controls
from volume40 import EMBED

from semipack.official import score_file

HERE = Path("experiments/r45b")
ROOT = HERE.parent


def declare(out: Path, method: str, hypothesis: str, files, budget: int, **kw) -> None:
    sources = [
        HERE / "audit45.py",
        ROOT / "r41/batch41.py",
        ROOT / "r41/priority41.py",
        ROOT / "r41/pilot41.py",
        ROOT / "r40/recover40.py",
        ROOT / "r40/volume40.py",
        ROOT / "r37/paired.py",
        ROOT / "r23/corner.py",
        CPP,
        DATA,
        A,
        B,
        BASE,
        *files,
    ]
    out.mkdir()
    write_report(
        out / "manifest.json",
        {
            "run_id": out.name,
            "created_utc": now_utc(),
            "command": shlex.join([".venv/bin/python", *sys.argv]),
            "solver_revision": solver_digest(),
            "scorer_commit": SCORER_COMMIT,
            "hypothesis": hypothesis,
            "method": method,
            "seed": "deterministic",
            "threads": 1,
            "budget_cpu_s": budget,
            "sources": {str(p): sha256_file(p) for p in sources},
            **kw,
        },
    )


def cases():
    return [
        *controls(),
        (1, BASE, BEST),
        *((1, Path(f"solutions/round{i}_official.json"), None) for i in (12, 14)),
        *(
            (0, RUNS / f"r39c_complete/{q}_{i}.json", None)
            for q in ("relaxed", "primary")
            for i in range(2)
        ),
        *((1, RUNS / f"r39d_witness/control{i}.json", None) for i in range(2)),
    ]


def pose(path: Path) -> np.ndarray:
    return np.array([[r[k] for k in ("x", "y", "theta")] for r in json.loads(path.read_bytes())])


def task_for(g: Shell, p: np.ndarray) -> np.ndarray:
    z = rel(p)
    diff = int(z[3, 2] - z[0, 2])
    opts = g.penalties[1 if diff > 0 else -1]
    tilt = next(i for i, (d, _) in enumerate(opts) if d == diff)
    return np.r_[z[1, 2], z[CORE, :2].ravel(), z[9, 2], tilt, 0][None, :]


def encode(meta, p: np.ndarray):
    base, u, _, steps = meta
    v = rel(p) - rel(base[0] * 1e-6)
    v[3, 2] -= int(steps[0])
    adjust = int(v[8, 2])
    v[8, 2] = 0
    lift = EMBED @ u[0]
    z = np.rint(np.linalg.lstsq(lift, v.ravel(), rcond=None)[0])
    np.testing.assert_array_equal(lift @ z, v.ravel())
    return z, adjust


def nearest(
    n: np.ndarray, rhs: np.ndarray, origin: np.ndarray, d: np.ndarray, residual: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Best feasible translation in hindsight and mean of feasible fixed vertices."""
    gram = d.T @ d
    best = origin - np.linalg.solve(gram, d.T @ residual)
    move = np.linalg.solve(gram, n.T).T
    single = best + ((rhs - n @ best) / (move * n).sum(axis=1))[:, None] * move
    vertices = np.linalg.solve(n[PAIRS_OF_WALLS], rhs[PAIRS_OF_WALLS, None])[:, :, 0]
    vertices = vertices[(vertices @ n.T <= rhs + 1e-8).all(axis=1)]
    opts = np.vstack((vertices, single, best))
    opts = opts[(opts @ n.T <= rhs + 1e-8).all(axis=1)]
    norms = np.linalg.norm(residual + (opts - origin) @ d.T, axis=1)
    return opts[np.argmin(norms)], vertices.mean(axis=0)


def trial(g: Shell, p: np.ndarray, target: float, cfg: dict):
    task = task_for(g, p)
    args, meta = prepare(g, task, target, 0)
    r, goal, grad, room, modes, quad = args
    z, adjust = encode(meta, p)
    residual = r[0] @ z - goal[0]
    original = np.linalg.norm(residual)
    base, x, mat = frames(g, task)
    np.testing.assert_array_equal(base, meta[0])
    rhs = g.b[FIXED] - g.a[FIXED, :45] @ x[0] + (target - g.model.state.radius) * 1e6
    t = g.translations(rhs[None])[0][0]
    q = np.linalg.qr(g.fit @ mat[0] @ meta[1][0])[0]
    d = q[:41].T @ (g.a[:, 45:47] * g.w[:, None])
    opt, mean = nearest(g.N, rhs, t, d, residual)
    opt_norm = np.linalg.norm(residual + d @ (opt - t))
    mean_norm = np.linalg.norm(residual + d @ (mean - t))
    u = modes[0, -1] + residual @ modes[0, :-1]
    sl = room[0] - residual @ grad[0]
    sl[:30] -= quad[:, :3] @ [u[0] ** 2, 2 * u[0] * u[1], u[1] ** 2]
    predicted = original <= cfg["radius"] and min(sl) >= 0 and np.linalg.norm(u) <= g.trust / 400
    stats, hits = solve(args, cfg["limit"], cfg["radius"], cfg["trust"])
    found = any(np.array_equal(v, z) for v in hits)
    if found:
        recovered = next(
            q
            for _, q in decode(meta, stats, hits)
            if np.array_equal(np.delete(rel(q).ravel(), 26), np.delete(rel(p).ravel(), 26))
        )
        np.testing.assert_array_equal(rel(p)[8, 2] - rel(recovered)[8, 2], adjust)
    return {
        "tilt": int(task[0, 10]),
        "angle8_adjust": adjust,
        "residual": original,
        "hindsight_residual": opt_norm,
        "vertex_mean_residual": mean_norm,
        "best_center": t.tolist(),
        "hindsight_center": opt.tolist(),
        "mean_center": mean.tolist(),
        "min_pair": min(sl[:30]),
        "min_wall": min(sl[30:]),
        "modes": (u * 400).tolist(),
        "hits": len(hits),
        "nodes": int(stats[0, 0]),
        "cap": bool(stats[0, 0] >= cfg["limit"] or len(hits) >= 512),
        "predicted": bool(predicted),
        "recovered": found,
    }


def main(out: Path):
    items = cases()
    cfg = parameters(4101)
    declare(
        out,
        "Inverse batch replay and fixed-translation residual minimization",
        "A different feasible translation puts a missed archived layout inside the R41 ball.",
        [p for _, p, _ in items],
        40,
        parameters=cfg,
        target="pinned score plus 1e-9",
    )
    start, cpu = time.monotonic(), time.process_time()
    models = [Shell(k, cfg["spread"], cfg["trust"]) for k in (0, 1)]
    records = []
    for k, path, expected in items:
        g = models[k]
        g.pad[:] = cfg["pad"]
        g.pad[g.fixed_pairs] = 0.00035
        verdict = score_file(path)
        assert verdict.valid and (expected is None or expected == verdict.score)
        record = trial(g, pose(path), verdict.score + 1e-9, cfg)
        record.update(path=str(path), branch=k, score=verdict.score)
        print(k, str(path), record, flush=True)
        records.append(record)
        if time.process_time() - cpu > 36:
            break
    write_report(
        out / "result.json",
        {
            "records": records,
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.monotonic() - start,
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=RUNS / "r45b_controls")
    main(parser.parse_args().out)
