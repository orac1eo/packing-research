"""Propose and certify local area constraints at the alternate packing."""

from __future__ import annotations

import itertools
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
from box import LEADER, F, U, digest, local_normals, now_utc, poses, save
from proof import walls
from r13c_stress import polygon_gradients
from repair31 import LIMIT, certify, long_patch, patch
from semicircle_packing.geometry import Semicircle, semicircle_polygon

RUNS = Path("experiments/runs")
REJECTED = RUNS / "r41d_s4113/rejected.json"
OUT = RUNS / "r42b_cuts"
K = 7


def begin(out, budget, method, hypothesis, *extra):
    out.mkdir()
    paths = [
        Path("experiments") / s
        for s in (
            "r41a/check41.py",
            "r41a/prove41.py",
            "r41a/branch41.py",
            "r31b/repair31.py",
            "r29/body13.py",
            "r25/box.py",
            "r17c/proof.py",
            "r17c/geometry.py",
            "r13c_stress.py",
            "r16_box.py",
            "r12_certificate.py",
        )
    ]
    save(
        out / "manifest.json",
        {
            "created_utc": now_utc(),
            "budget_cpu_s": budget,
            "seed": "deterministic",
            "threads": 1,
            "target": LEADER,
            "width": K,
            "method": method,
            "hypothesis": hypothesis,
            "sources": {
                str(p): digest(p)
                for p in [REJECTED, *paths, *Path("experiments/r42b").glob("*.py"), *extra]
            },
        },
    )


def build(grid):
    p = np.array(grid) / U
    shapes = [semicircle_polygon(Semicircle(*row)) for row in p]
    edges = np.array(
        [
            (i, j)
            for i, j in itertools.combinations(range(15), 2)
            if shapes[i].intersection(shapes[j]).area > 1e-9
        ]
    )
    cs = []
    for pair, jac in zip(edges, polygon_gradients(p, edges), strict=True):
        i, j = map(int, pair)
        lens = shapes[i].intersection(shapes[j])
        points = list(lens.exterior.coords)
        marks = [min(points), max(points)]
        scale = np.linalg.norm(jac[i, :2])
        g = [round(x * F / scale) for x in (*jac[i], jac[j, 2])]
        b = (1 - U * lens.area) / scale
        for use_long in (False, True):
            a, h = [
                long_patch(grid[t], 0, marks, 0, 0) if use_long else patch(grid[t], lens)
                for t in (i, j)
            ]
            for pad in (
                0.00035,
                0.001,
                0.002,
                0.004,
                0.008,
                0.016,
                0.032,
                0.064,
                0.128,
                0.256,
                0.512,
                1,
            ):
                rhs = round(F * (b + pad))
                least = certify(grid[i], grid[j], a, h, g, rhs, K, True)
                if least is not None:
                    assert least > LIMIT
                    cs.append(
                        [i, j, g, rhs, least, marks if use_long else None, pad, b, float(lens.area)]
                    )
                    print(
                        i,
                        j,
                        g,
                        rhs,
                        round(b, 7),
                        pad,
                        use_long,
                        round(time.process_time(), 3),
                        flush=True,
                    )
                    break
                if not use_long and pad >= 0.008:
                    break
            else:
                continue
            if cs and cs[-1][:2] == [i, j]:
                break
        else:
            print("Skipped", i, j, flush=True)
    return {"width": K, "normals": local_normals(p), "contacts": cs, "detected": len(edges)}


def main():
    start, cpu = time.perf_counter(), time.process_time()
    begin(
        OUT,
        65,
        "Inner-polygon corners and wall normals for the detected contacts",
        "The width-seven certificate method transfers to the alternate contact graph.",
    )
    grid = poses(REJECTED)
    cert = build(grid)
    save(OUT / "cuts.json", cert)
    result = {"contacts": len(cert["contacts"]), "detected": cert["detected"]}
    try:
        result["walls"] = len(list(walls(grid, K, cert["normals"], Fraction(LEADER))))
    except ValueError as exc:
        result["error"] = str(exc)
    result.update(cpu_s=time.process_time() - cpu, wall_s=time.perf_counter() - start)
    save(OUT / "result.json", result)
    print(result, flush=True)


if __name__ == "__main__":
    main()
