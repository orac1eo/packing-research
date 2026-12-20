"""Relax one integer block orthogonally before enumerating the other two."""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np
from _ledger import now_utc
from directions import Displaced
from pilot import BASE, POOL, score_file, sha256_file, write_report
from project import PAIRS, unimodular
from slices import FREE, THREE

OMIT = {"AB": (13, 14), "BC": (0, 3, 6, 7)}
SAMPLE = [37611, *range(32), *range(1000, 200000, 1000)]
LIMIT = 95000
RADIUS = 0.066


def subproblem(model, anchor, target, label, *, with_map=False):
    """Build a continuous relaxation with a shared metric for all tilt branches."""
    base, x, D = model.fixed(anchor)
    B = model.fit @ D @ model.lift
    bodies = FREE[np.argmax(model.lift, axis=0)] // 3
    omitted = np.isin(bodies, OMIT[label])
    free = np.linalg.qr(B[:, omitted])[0]
    retained = B[:, ~omitted]
    projected = retained - free @ (free.T @ retained)
    dim = projected.shape[1]
    U = unimodular(projected)
    Q, R = np.linalg.qr(projected @ U)
    tri = np.eye(32)
    tri[:dim, :dim] = R
    J = np.zeros((41, 32))
    J[:, :dim] = Q[:41] / model.w[:, None]
    # Keep only contact and wall combinations independent of the omitted bodies.
    pairs = PAIRS[~np.isin(model.model.edges[PAIRS], OMIT[label]).any(axis=1)]
    forbidden = np.isin(model.model.wall_ids, OMIT[label])
    cuts = model.dual[~(model.dual[:, forbidden] != 0).any(axis=1)]
    wall = cuts @ J[30:]
    steps, price = np.array(model.angles(base, 3)).T
    X = x + steps[:, None] * D[:, THREE]
    rhs = model.b - X @ model.a[:, :45].T
    rhs[:, 30:] += target
    rhs[:, 0] -= price
    y = np.hstack([(model.w * rhs - model.mean) @ model.eliminate.T, -X @ model.fit_scale.T])
    z = np.zeros((3, 32))
    z[:, :dim] = y @ Q
    bias = rhs - z @ J.T
    slack = bias[:, 30:] @ cuts.T
    ids = np.argsort(slack[0] / np.maximum(1e-12, np.linalg.norm(wall, axis=1)))[: 32 - len(pairs)]
    rows = np.vstack([J[pairs], wall[ids]])
    room = np.hstack([bias[:, pairs] + model.pad[pairs], slack[:, ids]])
    if len(pairs) and pairs[0] == 0:
        room[:, 0] += 0.004
    size = 32 - len(rows)
    if with_map:
        shared = ~np.isin(bodies[~omitted], OMIT["AB"] + OMIT["BC"])
        return (
            tri,
            z,
            np.pad(rows, ((0, size), (0, 0))),
            np.pad(room, ((0, 0), (0, size))),
            U[shared],
        )
    return tri, z, np.pad(rows, ((0, size), (0, 0))), np.pad(room, ((0, 0), (0, size)))


def screen(model, anchor, target, label):
    tri, centers, rows, room = subproblem(model, anchor, target, label)
    for z, b in zip(centers, room, strict=True):
        leaves, nodes = model.branch(tri, z, rows, b, RADIUS, LIMIT)
        yield [len(leaves), nodes]


def main(out: Path):
    out.mkdir()
    files = [
        BASE,
        POOL,
        Path("experiments/r23/projection.py"),
        Path("experiments/r21/joint.cpp"),
        Path("experiments/r21/directions.py"),
        Path("experiments/r19/slices.py"),
    ]
    write_report(
        out / "manifest.json",
        {
            "created_utc": now_utc(),
            "seed": "deterministic",
            "budget_cpu_s": 240,
            "threads": 1,
            "base": "d8b5d61",
            "radius": RADIUS,
            "limit": LIMIT,
            "frames": SAMPLE,
            "hypothesis": "Both joint projections can reject orientations at lower cost",
            "sources": {str(p): sha256_file(p) for p in files},
        },
    )
    start, cpu = time.perf_counter(), time.process_time()
    model = Displaced(360, 0.008, 720, 0, 0)
    target = (score_file(BASE).score - model.model.state.radius) * 1e6 + 0.0004
    control = np.array([[p[k] for k in ("x", "y", "theta")] for p in json.loads(BASE.read_bytes())])
    pool = np.load(POOL)
    found = False
    result = {}
    for label in ("full", "AB", "BC"):
        tick = time.process_time()
        data = []
        for j in SAMPLE:
            if label == "full":
                batch = list(model.candidates(pool[j], target, RADIUS, LIMIT, 3))
                found |= any(np.max(abs(q - control)) < 1e-10 for *_, poses in batch for q in poses)
                data.append([[n, nodes] for i, nodes, n, _ in batch])
            else:
                data.append(list(screen(model, pool[j], target, label)))
        hits, nodes = np.moveaxis(np.array(data), -1, 0)
        passed = (hits > 0) | (nodes >= LIMIT)
        if label == "full":
            raw = hits > 0
        record = {
            "cpu_s": time.process_time() - tick,
            "nodes": int(nodes.sum()),
            "passed": int(passed.sum()),
            "limits": int(((nodes >= LIMIT) | (hits == 512)).sum()),
            "lost_raw": int((raw & ~passed).sum()),
            "control": found,
        }
        result[label] = record
        print(label, record, flush=True)
        write_report(out / f"{label}.json", data)
    result.update(wall_s=time.perf_counter() - start, cpu_s=time.process_time() - cpu)
    write_report(out / "result.json", result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    main(parser.parse_args().out)
