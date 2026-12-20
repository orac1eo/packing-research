"""Necessary local inequalities for body 13 with arbitrary subsets of five fixed neighbors."""

from __future__ import annotations

import argparse
import json
import math
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
from box import F, S, U, chain, digest, poses, save
from geometry import area
from r13c_stress import polygon_gradients
from scipy.optimize import linprog
from semicircle_packing.geometry import Semicircle, semicircle_polygon

BODY = 13
NEIGHBORS = (3, 7, 10, 12, 14)
EDGES = np.array([sorted((i, BODY)) for i in NEIGHBORS])
OUT = Path("experiments/runs/r29b_body")
LIMIT = 2 * S * S // U


def patch(pose, lens):
    """Extract a triangle with the full diameter or the arc around the contact."""
    x, y, t = pose
    pts = chain(t)
    rel = np.asarray(lens.exterior.coords) - np.array([x, y]) / U
    if np.linalg.norm(rel, axis=1).min() < 0.98:
        return [pts[i] for i in (0, 2048, 4095)]
    diff = (np.arctan2(rel[:, 1], rel[:, 0]) - t / U + math.pi) % (2 * math.pi) - math.pi
    idx = (diff + math.pi / 2) * 4095 / math.pi
    return pts[max(0, math.floor(idx.min()) - 4) : math.ceil(idx.max()) + 5]


def rotate(points, h):
    """Rotate the inward vertices by h microradians, with error below 10/S."""
    assert abs(h) <= 1024
    t = Fraction(h, U)
    c = int((1 - t**2 / 2 + t**4 / 24 - t**6 / 720) * S)
    s = int((t - t**3 / 6 + t**5 / 120 - t**7 / 5040) * S)
    return [((a * c - b * s) // S, (a * s + b * c) // S) for a, b in points]


def certify(grid, j, first, second, coeff, rhs, k):
    """Cover all violating translations at each integer angle by an enlarged rectangle."""
    a, b, c = coeff
    length = a * a + b * b
    assert 0 < length <= (101 * F // 100) ** 2 and 0 < k <= 1024
    limit = 3 * k * F // 2
    x, y, _ = [grid[BODY][q] - grid[j][q] for q in range(3)]
    minimum = 10 * S * S
    for h in range(-k, k + 1):
        low = rhs - c * h
        if low > limit:
            continue
        rotated = rotate(first, h)
        for n in (low - 1, limit + 1):
            for v in (-limit - 1, limit + 1):
                dx = x * S // U + (a * n - b * v) * S // (U * length)
                dy = y * S // U + (b * n + a * v) * S // (U * length)
                shifted = [(u + dx, w + dy) for u, w in rotated]
                value = area(shifted, second) if len(second) < len(first) else area(second, shifted)
                if value <= LIMIT:
                    return None
                minimum = min(minimum, value)
    return minimum


def cuts(grid, k):
    p = np.asarray(grid) / U
    shapes = [semicircle_polygon(Semicircle(*r)) for r in p]
    gradients = polygon_gradients(p, EDGES)[:, BODY]
    rows = []
    for j, g in zip(NEIGHBORS, gradients, strict=True):
        scale = np.linalg.norm(g[:2])
        coeff = [round(v * F / scale) for v in g]
        lens = shapes[BODY].intersection(shapes[j])
        first, second = patch(grid[BODY], lens), patch(grid[j], lens)
        gap = (1 - U * lens.area) / scale
        if k == 1024 and j == 10:
            continue
        pads = (0.009, 0.015, 0.032, 0.08, 0.16)
        if k == 1024:
            pads = (3.2, 3.8, 5.0) if j in (3, 7) else (1.6, 2.2, 3.0)
        for pad in pads:
            rhs = round(F * (gap + pad))
            lower = certify(grid, j, first, second, coeff, rhs, k)
            if lower is not None:
                rows.append(
                    {
                        "neighbor": j,
                        "coeff": coeff,
                        "rhs": rhs,
                        "pad": pad,
                        "area_lower": lower,
                        "linear_gap": gap,
                    }
                )
                break
        else:
            raise ValueError(f"No cut for {j}")
    return rows


def necessary(rows, k):
    """Enumerate x,h and derive exact integral intervals in y."""
    h, x = np.mgrid[-k : k + 1, -k : k + 1].reshape(2, -1)
    lows = []
    highs = []
    for row in rows:
        a, b, c = row["coeff"]
        assert b != 0 and max(map(abs, (a, b, c, row["rhs"]))) < 10**13
        right = row["rhs"] - a * x - c * h
        if b > 0:
            highs.append(np.minimum(k, right // b))
            lows.append(np.full(len(x), -k))
        else:
            lows.append(np.maximum(-k, -(right // (-b))))
            highs.append(np.full(len(x), k))
    cases = []
    for mask in range(1 << len(rows)):
        fixed = [i for i in range(len(rows)) if mask & (1 << i)]
        low = (
            np.maximum.reduce([lows[i] for i in fixed], initial=-k)
            if fixed
            else np.full(len(x), -k)
        )
        high = (
            np.minimum.reduce([highs[i] for i in fixed], initial=k) if fixed else np.full(len(x), k)
        )
        count = int(np.maximum(0, high - low + 1).sum())
        case = {"fixed": [rows[i]["neighbor"] for i in fixed], "count": count}
        if 0 < count <= 5:
            case["allowed"] = [
                [int(x[i]), y, int(h[i])]
                for i in np.flatnonzero(high >= low)
                for y in range(low[i], high[i] + 1)
            ]
        cases.append(case)
    return cases


def balance(rows, k):
    """Bound uniform relaxation by nonnegative integer aggregation."""
    A = np.array([r["coeff"] for r in rows])
    b = np.array([r["rhs"] for r in rows])
    lp = linprog(
        [0, 0, 0, 1],
        np.column_stack((A / F, -np.ones(len(b)))),
        b / F,
        bounds=[(-k, k)] * 3 + [(None, None)],
    )
    assert lp.success
    m = [max(0, round(-w * 10**12)) for w in lp.ineqlin.marginals]
    residual = [sum(w * r["coeff"][i] for w, r in zip(m, rows, strict=True)) for i in range(3)]
    excess = -sum(w * r["rhs"] for w, r in zip(m, rows, strict=True)) - k * sum(map(abs, residual))
    return {
        "weights": m,
        "residual": residual,
        "excess": excess,
        "deficit_micro": excess / (sum(m) * F),
    }


def project(rows, k):
    """Bound each coordinate with a rounded nonnegative multiplier vector."""
    A = np.array([r["coeff"] for r in rows])
    b = np.array([r["rhs"] for r in rows])
    bounds = []
    for axis in range(3):
        for sign in (-1, 1):
            e = np.eye(3, dtype=int)[axis] * sign
            lp = linprog(-e, A / F, b / F, bounds=[(-k, k)] * 3)
            assert lp.success
            weight = 10**9
            m = [max(0, round(-w * weight)) for w in lp.ineqlin.marginals]
            residual = [
                sum(w * r["coeff"][i] for w, r in zip(m, rows, strict=True))
                - weight * F * int(e[i])
                for i in range(3)
            ]
            cap = sum(w * r["rhs"] for w, r in zip(m, rows, strict=True)) + k * sum(
                map(abs, residual)
            )
            upper = cap // (weight * F)
            bounds.append(
                {"axis": axis, "sign": sign, "weights": m, "residual": residual, "upper": upper}
            )
    return bounds


def wide(out):
    start, cpu = time.perf_counter(), time.process_time()
    manifest = json.loads((OUT / "manifest.json").read_text())
    out.mkdir()
    save(
        out / "manifest.json",
        manifest
        | {
            "stage": "Extend the four-facet obstruction to 1024 by narrowing to 64",
            "script_sha256": digest(Path("experiments/r29/body13.py")),
            "shared": "round29 B",
        },
    )
    results = []
    for f in manifest["cases"]:
        grid = poses(Path(f))
        rows = cuts(grid, 1024)
        bounds = project(rows, 1024)
        report = {
            "path": str(f),
            "rows": rows,
            "bounds": bounds,
            "max_width": max(row["upper"] for row in bounds),
        }
        print(f, report["max_width"], time.process_time() - cpu, flush=True)
        save(out / (Path(f).parent.name + ".json"), report)
        results.append({"path": str(f), "max_width": report["max_width"]})
        chain.cache_clear()
        if time.process_time() - cpu > 113:
            break
    save(
        out / "result.json",
        {
            "cases": results,
            "wall_s": time.perf_counter() - start,
            "cpu_s": time.process_time() - cpu,
        },
    )


def main(out):
    start, cpu = time.perf_counter(), time.process_time()
    manifest = json.loads((OUT / "manifest.json").read_text())
    if out != OUT:
        out.mkdir()
        save(out / "manifest.json", manifest)
    paths = list(map(Path, manifest["cases"]))
    files = paths + [
        Path("experiments/r29/body13.py"),
        Path("experiments/r17c/geometry.py"),
        Path("experiments/r13c_stress.py"),
    ]
    save(out / "inputs.json", {str(p): digest(p) for p in files})
    results = []
    for path in paths:
        k = 64
        grid = poses(path)
        rows = cuts(grid, k)
        cases = necessary(rows, k)
        balance_result = balance(rows, k)
        minimal = [
            s["fixed"]
            for s in cases
            if not s["count"]
            and not any(set(q["fixed"]) < set(s["fixed"]) for q in cases if not q["count"])
        ]
        rec = {
            "path": str(path),
            "width": k,
            "rows": rows,
            "subsets": cases,
            "minimal_obstructions": minimal,
            "price": balance_result,
        }
        print(
            path,
            cases[-1],
            minimal,
            balance_result["deficit_micro"],
            time.process_time() - cpu,
            flush=True,
        )
        save(out / (path.parent.name + ".json"), rec)
        results.append(
            {
                "path": str(path),
                "full": cases[-1],
                "minimal_obstructions": minimal,
                "price": balance_result,
            }
        )
        chain.cache_clear()
        if time.process_time() - cpu > 116:
            break
    assert [0, 0, 0] in results[0]["full"]["allowed"]
    save(
        out / "result.json",
        {
            "cases": results,
            "wall_s": time.perf_counter() - start,
            "cpu_s": time.process_time() - cpu,
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=OUT)
    parser.add_argument("--wide", action="store_true")
    args = parser.parse_args()
    if args.wide:
        wide(args.out / "wide")
    else:
        main(args.out)
