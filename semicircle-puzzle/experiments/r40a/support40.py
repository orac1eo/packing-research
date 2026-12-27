"""Tighten wall triples with one local normal update and a global dual inequality."""

import json
import time
from pathlib import Path

import numpy as np
from _ledger import now_utc
from control import INPUTS
from paired import RUNS, A, B, Paired, sha256_file, write_report

from semipack.geometry import min_enclosing_circle

OUT = RUNS / "r40a_support"
SOURCE = Path("experiments/r40a/support40.py")
FILES = [
    *((branch, file) for branch, _, file, _ in INPUTS),
    *(
        (0, RUNS / f"r39c_complete/{label}_{i}.json")
        for label in ("relaxed", "primary")
        for i in range(2)
    ),
    *((1, RUNS / f"r39d_witness/control{i}.json") for i in range(2)),
]


def tangent(points, radii, facing, origin):
    """Solve batched support triples. A row with a negative multiplier is ineligible."""
    diff = points - origin[:, None, :]
    norm = np.linalg.norm(diff, axis=2)
    normals = diff / norm[:, :, None]
    if np.any((radii > 0) & (np.sum(facing * normals, axis=2) < 0)):
        raise ValueError("A requested radial point is outside its arc")
    mat = np.concatenate([normals, np.ones_like(norm[:, :, None])], axis=2)
    solved = np.linalg.inv(mat)
    update = (solved @ (norm + radii)[:, :, None])[:, :, 0]
    dual = solved[:, 2]
    value = np.where(dual.min(axis=1) >= 0, update[:, 2], -np.inf)
    return value, origin + update[:, :2], dual


def support(g, p):
    """Use the common angle gauge to align the fixed normals to each trial."""
    c, s = np.cos(p[1, 2]), np.sin(p[1, 2])
    ids = g.model.wall_ids
    assert np.array_equal(ids[:2], [1, 1])
    points = (p[ids, :2] - p[1, :2]) @ np.array([[c, -s], [s, c]]) + g.original[1, :2]
    points[:2, 1] += [1, -1]
    radii = (ids != 1).astype(float)
    theta = p[ids, 2] - p[1, 2]
    facing = np.stack([np.cos(theta), np.sin(theta)], axis=1)
    triple = np.nonzero(g.dual > 0)[1].reshape(-1, 3)
    normals = g.model.wall_grad[:, :2]
    if np.any((radii > 0) & (np.sum(facing * normals, axis=1) < 0)):
        raise ValueError("Reference normal is outside the current arc")
    fixed = g.dual @ (np.sum(normals * points, axis=1) + radii)
    args = points[triple], radii[triple], facing[triple]
    origin = np.zeros((len(triple), 2))
    direct, trial, _ = tangent(*args, origin)
    refined, _, dual = tangent(*args, trial)
    i = int(refined.argmax())
    return {
        "fixed": float(fixed.max()),
        "current": float(direct.max()),
        "updated": float(refined[i]),
        "bodies": ids[triple[i]].tolist(),
        "normals_origin_in_frame": trial[i].tolist(),
        "weights": dual[i].tolist(),
    }


def main():
    OUT.mkdir()
    start, cpu = time.perf_counter(), time.process_time()
    write_report(
        OUT / "manifest.json",
        {
            "started": now_utc(),
            "budget_cpu_s": 60,
            "method": "Rebalanced supporting triples at the first Newton iterate",
            "hypothesis": "An updated normal bound improves the fixed wall dual on both branches.",
            "inputs": {
                str(p): sha256_file(p)
                for p in [
                    A,
                    B,
                    SOURCE,
                    Path("experiments/r37/paired.py"),
                    *[path for _, path in FILES],
                ]
            },
        },
    )
    models = [Paired(i) for i in (0, 1)]
    records = []
    for branch, file in FILES:
        p = np.array(
            [[row[k] for k in ("x", "y", "theta")] for row in json.loads(file.read_bytes())]
        )
        result = support(models[branch], p)
        radius = min_enclosing_circle(p[:, :2], p[:, 2])[2]
        gaps = [radius - result[key] for key in ("fixed", "current", "updated")]
        assert min(gaps) > -1e-12
        result.update(branch=branch, path=str(file), direct_radius=radius, gaps=gaps)
        print(branch, file, result["bodies"], gaps)
        records.append(result)
    write_report(
        OUT / "result.json",
        {
            "records": records,
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.perf_counter() - start,
        },
    )


if __name__ == "__main__":
    main()
