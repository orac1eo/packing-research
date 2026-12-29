"""Independent contact-circle geometry at fixed signed orientation and grid radius."""

import argparse
import json
import shlex
import sys
import time
from itertools import combinations
from pathlib import Path

import numpy as np
from _ledger import SCORER_COMMIT, now_utc, solver_digest
from audit45 import pose, task_for
from control import rel
from paired import FIXED, RUNS, A, B, rotations, sha256_file, write_report
from pilot41 import BASE, Shell

from semipack.geometry import min_enclosing_circle
from semipack.official import score_file

HERE = Path("experiments/r46b")
SCALE = 1e6
FIX = np.array(FIXED) - 30
FREE = np.setdiff1d(np.arange(11), FIX)
TRIPLES = np.array(list(combinations(range(11), 3)))
TEMPLATE = np.array([1, 1, 0, 2, 4, 5, 6, 7, 8, 11, 12])
MARGINS = (1600, 32)
ARCHIVE = RUNS / "r45b_controls/result.json"
CONTROL = RUNS / "r46b_supports"


def declare(out: Path, method: str, hypothesis: str, files, budget: int, **options):
    files = [
        HERE / "support46.py",
        HERE.parent / "r45b/audit45.py",
        HERE.parent / "r37/paired.py",
        HERE.parent / "r36/alternate.py",
        HERE.parent / "r40/volume40.py",
        A,
        B,
        BASE,
        *files,
    ]
    out.mkdir()
    write_report(
        out / "manifest.json",
        {
            "created_utc": now_utc(),
            "method": method,
            "hypothesis": hypothesis,
            "budget_cpu_s": budget,
            "seed": "deterministic",
            "threads": 1,
            "command": shlex.join([".venv/bin/python", *sys.argv]),
            "solver_revision": solver_digest(),
            "scorer_commit": SCORER_COMMIT,
            "inputs": {str(p): sha256_file(p) for p in files},
            **options,
        },
    )


def support_rows(g: Shell, rows: np.ndarray):
    """Return five exact wall points and six center predictions in grid steps."""
    np.testing.assert_array_equal(g.model.wall_ids, TEMPLATE)
    theta = rows[:, 0].astype(float)
    turn = rotations(theta)
    z = g.original[TEMPLATE, :2] - g.original[1, :2]
    p = (z @ turn) * SCALE
    p[:, FIX[:2]] = turn[:, None, 1, :] * np.array([SCALE, -SCALE])[None, :, None]
    p[:, FIX[2:]] = rows[:, 1:7].reshape(-1, 3, 2)
    origin = -g.original[1, :2] @ turn * SCALE
    return p, origin


def row_radii() -> np.ndarray:
    return np.r_[0, 0, np.full(9, SCALE)]


def balanced(n: np.ndarray):
    matrix = np.column_stack((n, np.ones(len(n))))[TRIPLES]
    weights = np.linalg.inv(matrix)[:, 2, :]
    return TRIPLES[(weights > 0).all(axis=1)]


def intersections(points: np.ndarray, r: np.ndarray) -> np.ndarray:
    """The two common centers at support distances r from the supplied points."""
    step = points[:, 1] - points[:, 0]
    gap = np.linalg.norm(step, axis=1)
    d = (gap**2 + r[0] ** 2 - r[1] ** 2) / (2 * gap)
    height = np.sqrt(r[0] ** 2 - d**2)
    step /= gap[:, None]
    mid = points[:, 0] + step * d[:, None]
    perp = step[:, ::-1] * [-1, 1]
    return np.stack([mid + perp * height[:, None], mid - perp * height[:, None]], axis=1)


def exact_support(p: np.ndarray, center: np.ndarray):
    """Recover the active triple directly from the 11 physical support functions."""
    r = np.linalg.norm(p - center, axis=1)
    normals = (p - center) / r[:, None]
    radius = r + row_radii()
    order = np.argsort(-radius)
    rows = np.sort(order[:3])
    weights = np.linalg.inv(np.column_stack((normals[rows], np.ones(3))))[2]
    return rows, weights, radius[order[0]] - radius[order[2]], radius[order[2]] - radius[order[3]]


def topology(g: Shell):
    v = g.original[TEMPLATE, :2].copy()
    v[:2] += [[0, 1], [0, -1]]
    n = v / np.linalg.norm(v, axis=1)[:, None]
    shape = g.original.copy()
    xy, theta = shape[:, :2], shape[:, 2]
    facing = np.column_stack((np.cos(theta), np.sin(theta)))
    radial = np.sum(xy * facing, axis=1)
    unused = np.setdiff1d(np.arange(15), TEMPLATE)
    interior = g.model.state.radius - 1 - np.linalg.norm(xy[unused], axis=1)
    triple = balanced(n)
    prod = n @ n.T
    np.fill_diagonal(prod, 0)
    return {
        "wall_normals": n.tolist(),
        "triples": triple.tolist(),
        "free_counts": np.bincount(np.isin(triple, FREE).sum(axis=1), minlength=4).tolist(),
        "unused": unused.tolist(),
        "unused_disk_gaps": interior.tolist(),
        "body1_facing": float(radial[1]),
        "radial_min_dot": float(min(radial[TEMPLATE[2:]])),
        "min_distance_to_antipodal_rad": float(np.arccos(-np.min(prod))),
        "min_wall_radius": float(min(np.linalg.norm(v, axis=1))),
    }


def record(g: Shell, row: dict):
    path = Path(row["path"])
    z = pose(path)
    source = score_file(path)
    assert source.valid and source.score == row["score"]
    key = task_for(g, z)
    p, origin = support_rows(g, key)
    actual = p[0].copy()
    actual[FREE] = rel(z)[TEMPLATE[FREE], :2]
    cx, cy, radius = min_enclosing_circle(z[:, :2], z[:, 2])
    center = (np.array([cx, cy]) - z[1, :2]) * SCALE
    support, weights, gap, next_gap = exact_support(actual, center)
    fixed = support[np.isin(support, FIX)]
    free = support[np.isin(support, FREE)]
    chosen = np.r_[fixed, free]
    rr = source.score * SCALE - row_radii()[chosen[:2]]
    centers = intersections(actual[chosen[:2]][None], rr)[0]
    t = centers[np.argmin(np.linalg.norm(centers - origin, axis=1))]
    dist = np.linalg.norm(actual - t, axis=1) + row_radii()
    err = dist[chosen[-1]] - source.score * SCALE
    errors = abs(actual - p[0])
    return {
        **{k: row[k] for k in ("path", "score", "branch")},
        "key": key[0, :10].tolist(),
        "tilt": int(key[0, 10]),
        "rows": support.tolist(),
        "support_ids": TEMPLATE[support].tolist(),
        "weights": weights.tolist(),
        "fixed_count": len(fixed),
        "free_rows": free.tolist(),
        "active_gaps": [gap, next_gap],
        "center": center.tolist(),
        "center_error": float(np.linalg.norm(t - center)),
        "center_movement": float(np.linalg.norm(t - origin[0])),
        "largest_center_step": float(errors.max()),
        "third_error": float(err),
        "max_fixed_excess": float(max(dist[FIX] - source.score * SCALE)),
        "mec": radius,
        "pinned_difference": radius - source.score,
    }


def main(out: Path):
    rows = json.loads(ARCHIVE.read_bytes())["records"]
    declare(
        out,
        "Recover actual MEC wall triples and intersect the first two supports",
        "All controls have three balancing supports with at least one fixed wall.",
        [ARCHIVE, *[Path(r["path"]) for r in rows]],
        42,
        margins=MARGINS,
    )
    start, cpu = time.monotonic(), time.process_time()
    geom, cases = [], []
    for k in (0, 1):
        g = Shell(k)
        geom.append(topology(g))
        print(k, geom[-1], flush=True)
        for row in rows:
            if row["branch"] != k:
                continue
            entry = record(g, row)
            cases.append(entry)
            print(
                entry["path"],
                entry["support_ids"],
                entry["third_error"],
                entry["largest_center_step"],
                flush=True,
            )
    write_report(
        out / "result.json",
        {
            "geometry": geom,
            "cases": cases,
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.monotonic() - start,
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=CONTROL)
    main(parser.parse_args().out)
