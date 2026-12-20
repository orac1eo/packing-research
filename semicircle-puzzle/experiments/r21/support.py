"""Project fixed-frame contacts onto the two coordinates of body 5."""

from __future__ import annotations

import json
import time
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import sqrt
from pathlib import Path

import numpy as np
from r12_certificate import SCALE, TERMS, normal
from scipy.optimize import linprog

OUT = Path("experiments/runs/r21a_support")
GRID = 10**6
LIMIT = 128
TARGET = "2.9485269238856113"


def poses() -> np.ndarray:
    manifest = json.loads((OUT / "manifest.json").read_bytes())
    raw = Path(manifest["source"]).read_bytes()
    if sha256(raw).hexdigest() != manifest["sha256"]:
        raise ValueError("Changed grid file")
    return np.rint(
        np.array([[r[k] for k in ("x", "y", "theta")] for r in json.loads(raw)]) * GRID
    ).astype(int)


def project(rows: np.ndarray) -> tuple[list[list[float]], list[list[float]]]:
    from pilot import POOL
    from project import MOVING, PAIRS
    from slices import FREE, LIFT, THREE, Slices

    model = Slices(455, 0.008, 950)
    base, x, D = model.fixed(np.load(POOL)[37611])
    delta = rows - base
    delta[:, :2] -= delta[1, :2]
    k = delta.ravel()[FREE]
    assert (delta[5, :2] == k[np.isin(FREE, [15, 16])]).all()
    initial = x + D @ k
    derivative = model.a[:, :45]
    penalty = next(p for jump, p in model.angles(base, 3) if jump == k[THREE] - k[2])
    rhs = model.b - derivative @ initial
    rhs[30:] += (float(TARGET) - model.model.state.radius) * GRID
    rhs[0] -= penalty
    g = derivative @ D @ LIFT
    active = np.r_[PAIRS, 30 + MOVING[MOVING != 5]]
    margin = np.zeros(41)
    margin[active] = 1 / model.w[active]
    A = np.column_stack([g, model.a[:, 45:47], margin])
    body = np.flatnonzero(np.isin(np.delete(FREE, THREE), [15, 16]))
    bounds = [(-1200, 1200)] * 31 + [(None, None)] * 2 + [(0, None)]
    objective = np.zeros(34)
    for idx in body:
        bounds[idx] = (-LIMIT, LIMIT)
    changes = []
    for dx in range(-LIMIT, LIMIT + 1):
        bounds[body[0]] = (dx, dx)
        bounds[body[1]] = (-LIMIT, LIMIT)
        ys = []
        for sign in [-1, 1]:
            objective[body[1]] = sign
            ans = linprog(objective, A, rhs, bounds=bounds)
            if ans.success:
                ys.append(ans.x[body[1]])
            elif ans.status != 2:
                raise ValueError(ans.message)
        if not ys:
            continue
        for dy in range(int(np.ceil(min(ys) - 1e-8)), int(np.floor(max(ys) + 1e-8)) + 1):
            bounds[body[1]] = (dy, dy)
            cost = np.zeros(34)
            cost[-1] = -1
            ans = linprog(cost, A, rhs, bounds=bounds)
            if ans.success:
                changes.append([dx, dy, -ans.fun])
    changes.sort(key=lambda row: -row[2])
    # Reuse the slack column as a common displacement bound on companion coordinates.
    A[:, -1] = 0
    coords = np.delete(np.eye(34)[:31], body, axis=0)
    box = np.vstack((coords, -coords))
    box[:, -1] = -1
    motion = []
    for dx, dy, _ in changes[:7]:
        bounds[body[0]] = (dx, dx)
        bounds[body[1]] = (dy, dy)
        ans = linprog(
            np.eye(34)[-1], np.vstack((A, box)), np.r_[rhs, np.zeros(len(box))], bounds=bounds
        )
        assert ans.success
        motion.append([dx, dy, ans.fun])
    return changes, motion


def frame(rows: np.ndarray) -> list[tuple[int, int, int, int]]:
    return [
        (int(x), int(y), *(int(v * SCALE) for v in normal(Fraction(int(t), GRID))))
        for x, y, t in rows
    ]


THRESHOLD = (Fraction(TARGET) - 1) * GRID


def check(
    points: list[tuple[int, int, int, int]], dx: int, dy: int
) -> tuple[float, bool, list[int]]:
    """Return approximate radius, exact target test and violated walls at the support center."""
    ax, ay = points[2][:2]
    ux, uy = points[5][0] + dx - ax, points[5][1] + dy - ay
    vx, vy = points[11][0] - ax, points[11][1] - ay
    u2, v2 = ux * ux + uy * uy, vx * vx + vy * vy
    assert 0 < ux * vx + uy * vy < min(u2, v2)
    d = 2 * (ux * vy - uy * vx)
    assert d > 0
    h, k = u2 * vy - v2 * uy, ux * v2 - vx * u2
    r2 = h * h + k * k
    below = r2 * THRESHOLD.denominator**2 < (d * THRESHOLD.numerator) ** 2
    failed = []
    for i, (px, py, c, s) in enumerate(points):
        x = (px - ax + (dx if i == 5 else 0)) * d - h
        y = (py - ay + (dy if i == 5 else 0)) * d - k
        delta = x * x + y * y - r2
        err = (abs(x) + abs(y)) * (TERMS // 2 + 2)
        dot = x * c + y * s
        if i in (2, 5, 11):
            assert delta == 0 and dot > err
        elif delta > 0:
            if dot > err:
                failed.append(i)
                continue
            assert dot < -err
            factor = 2 * GRID * d
            lhs = SCALE * delta + factor * abs(x * s - y * c)
            rhs = (factor * SCALE) ** 2 * r2
            if (lhs + factor * err) ** 2 > rhs:
                assert lhs > factor * err and (lhs - factor * err) ** 2 > rhs
                failed.append(i)
    return 1 + sqrt(r2) / (GRID * d), below, failed


def scan(rows: np.ndarray, changes: list[list[float]]) -> dict:
    points = frame(rows)
    projected = {(x, y) for x, y, _ in changes}
    hit = core = all_ok = intersection = 0
    counts = [0] * 15
    offsets = {(x, y) for x, y, _ in changes[:7]} | {(0, 0), (2, 0)}
    examples = []
    for x, y in product(range(-LIMIT, LIMIT + 1), repeat=2):
        radius, below, failed = check(points, x, y)
        if (x, y) in offsets:
            examples.append([x, y, radius, failed])
        if below:
            hit += 1
            core += not set(failed).intersection({1, 8, 9})
            all_ok += not failed
            intersection += (x, y) in projected
            for i in failed:
                counts[i] += 1
    # Replace 5 by a copy of 0 to isolate the unavoidable (2,0,11) obstruction.
    points[5] = points[0]
    bound, below, _ = check(points, 0, 0)
    assert not below
    return {
        "fixed_0_bound": bound,
        "tested": (2 * LIMIT + 1) ** 2,
        "below": hit,
        "core_ok": core,
        "all_ok": all_ok,
        "violations": counts,
        "lp": len(changes),
        "intersection": intersection,
        "examples": examples,
    }


if __name__ == "__main__":
    import sys

    start, cpu = time.perf_counter(), time.process_time()
    rows = poses()
    changes, motion = project(rows)
    result = scan(rows, changes)
    result.update(
        min_motion=motion, wall_s=time.perf_counter() - start, cpu_s=time.process_time() - cpu
    )
    print(result)
    if "--save" in sys.argv:
        (OUT / "projected.json").write_text(json.dumps(changes) + "\n")
        (OUT / "result.json").write_text(json.dumps(result, indent=2) + "\n")
