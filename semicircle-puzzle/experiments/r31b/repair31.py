"""Exclude local repairs of four saved grids via certified integer inequalities."""

import argparse
import json
import platform
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
from body13 import LIMIT, patch, rotate
from box import (
    CONTROL,
    EDGES,
    FILE,
    LEADER,
    SCORER_COMMIT,
    F,
    S,
    U,
    chain,
    digest,
    local_normals,
    now_utc,
    poses,
    save,
)
from geometry import area
from geometry import patch as long_patch
from proof import walls
from r13c_stress import polygon_gradients
from semicircle_packing.geometry import Semicircle, semicircle_polygon

FREE = (3, 7, 13, 14)
CASES = (FREE[:-1], FREE[1:], FREE)
RUNS = Path("experiments/runs")
INPUTS = [FILE] + [
    RUNS / f"r30{s}/area_failure.json" for s in ("b_s3001", "b_s3003", "b_s3004", "c_s3011")
]


def certify(p, q, first, second, g, rhs, k, both):
    """Round 17 relative rotation, with round 29 inner polygons."""
    a, b, c, e = g
    x, y = p[0] - q[0], p[1] - q[1]
    d = a * a + b * b
    assert 0 < d <= (101 * F // 100) ** 2 and x * x + y * y <= 4 * U * U and 0 < k <= 512
    if both:
        residual = abs(a * y - b * x - (c + e) * U)
        error = (residual * k + 5 * k * k * F + U - 1) // U
        limit = 5 * k * F
        span = 2 * k
    else:
        error = 0
        limit = 3 * k * F // 2
        span = k
    minimum = 10 * S * S
    for h in range(-span, span + 1):
        low = rhs - c * h - error
        if low > limit:
            continue
        poly = rotate(first, h)
        for n in (low - 1, limit + 1):
            for v in (-limit - 1, limit + 1):
                dx = x * S // U + (a * n - b * v) * S // (U * d)
                dy = y * S // U + (b * n + a * v) * S // (U * d)
                shifted = [(u + dx, w + dy) for u, w in poly]
                val = area(shifted, second) if len(second) < len(first) else area(second, shifted)
                if val <= LIMIT:
                    return None
                minimum = min(minimum, val)
    return minimum


def generate(grid, k, bound):
    rows = np.asarray(grid) / U
    edges = np.asarray([p for p in json.loads(EDGES.read_bytes())["pairs"] if set(p) & set(FREE)])
    shapes = [semicircle_polygon(Semicircle(*r)) for r in rows]
    contacts = []
    for pair, jac in zip(edges, polygon_gradients(rows, edges), strict=True):
        i, j = map(int, pair)
        if i not in FREE:
            i, j = j, i
        scale = np.linalg.norm(jac[i, :2])
        g = [round(v * F / scale) for v in (*jac[i], jac[j, 2])]
        lens = shapes[i].intersection(shapes[j])
        first, second = patch(grid[i], lens), patch(grid[j], lens)
        if (i, j) in ((3, 7), (3, 14), (14, 9), (14, 10)):
            points = list(lens.exterior.coords)
            marks = [min(points), max(points)]
            first, second = [long_patch(grid[t], 0, marks, 0, 0) for t in (i, j)]
        for pad in (0.002, 0.005, 0.012, 0.03, 0.08, 0.25, 1, 4, 16, 64, 256):
            rhs = round(F * ((1 - U * lens.area) / scale + pad))
            minimum = certify(grid[i], grid[j], first, second, g, rhs, k, j in FREE)
            if minimum is not None:
                contacts.append([i, j, g, rhs, minimum, pad])
                break
        else:
            raise ValueError(pair)
    normals = local_normals(rows)
    return {
        "contacts": contacts,
        "normals": normals,
        "walls": list(walls(grid, k, normals, Fraction(bound))),
    }


def search(proof, k, free, reject=None):
    """Exact finite domains. Each constraint contains at most two free bodies."""
    base = np.mgrid[-k : k + 1, -k : k + 1, -k : k + 1].reshape(3, -1).T
    domains = {i: base for i in free}
    rows = []
    for i, j, (a, b, c, e), rhs, *_ in proof["contacts"]:
        rows.append([2, rhs, i, a, b, c, j, -a, -b, e])
    rows.extend(proof["walls"])
    pairs = []
    for n, rhs, *blocks in rows:
        assert len(blocks) == 4 * n and max(map(abs, [rhs, *blocks])) < 10**15 and k <= 64
        parts = [
            (i, [a, b, c]) for i, a, b, c in zip(*[iter(blocks)] * 4, strict=True) if i in free
        ]
        if len(parts) == 2:
            (i, g), (j, h) = parts
            pairs.append((i, g, j, h, rhs))
        elif len(parts) == 1:
            ((i, g),) = parts
            domains[i] = domains[i][domains[i] @ g <= rhs]
        elif parts or rhs < 0:
            raise ValueError("Unexpected wall")
    sizes = [len(domains[i]) for i in free]
    nodes = 0

    def visit(d):
        nonlocal nodes
        nodes += 1
        if any(len(v) == 0 for v in d.values()):
            return None
        while True:
            changed = False
            for i, g, j, h, rhs in pairs:
                u, v = d[i] @ g, d[j] @ h
                if u.min() + v.min() > rhs:
                    return None
                if u.max() + v.min() > rhs:
                    d[i] = d[i][u <= rhs - v.min()]
                    changed = True
                if v.max() + u.min() > rhs:
                    d[j] = d[j][v <= rhs - u.min()]
                    changed = True
            if not changed:
                break
        i = min((i for i in d if len(d[i]) > 1), key=lambda i: len(d[i]), default=None)
        if i is None:
            leaf = [d[j][0].tolist() for j in free]
            return None if reject and reject(leaf) else leaf
        for half in np.array_split(d[i], 2):
            answer = visit(d | {i: half})
            if answer is not None:
                return answer
        return None

    witness = visit(domains)
    return {"free": free, "unary_sizes": sizes, "nodes": nodes, "witness": witness}


def run(out, width):
    start, cpu = time.monotonic(), time.process_time()
    out.mkdir()
    sources = [
        Path(__file__),
        EDGES,
        *[
            Path("experiments") / p
            for p in (
                "r25/box.py",
                "r17c/geometry.py",
                "r17c/proof.py",
                "r29/body13.py",
                "r13c_stress.py",
                "r16_box.py",
                "r12_certificate.py",
            )
        ],
    ]
    save(
        out / "manifest.json",
        {
            "created_utc": now_utc(),
            "seed": "deterministic",
            "threads": 1,
            "budget_cpu_s": 420,
            "platform": platform.platform(),
            "scorer_commit": SCORER_COMMIT,
            "inputs": {str(p): digest(p) for p in INPUTS},
            "sources": {str(p): digest(p) for p in sources},
            "hypothesis": "Neither triple nor the union permits a local repair at the leading radius",
            "method": "Relative polygon area cuts and support triples with finite domain propagation",
            "free": CASES,
            "leader": LEADER,
            "control": CONTROL,
            "width": width,
            "fallback": 4,
        },
    )
    results = []
    for path in INPUTS:
        for k in (width, 4):
            bound = CONTROL if path == FILE else LEADER
            proof = generate(poses(path), k, bound)
            name = f"{path.parent.name}_{k}.json"
            save(out / name, proof)
            tests = [search(proof, k, free) for free in CASES]
            record = {"path": str(path), "proof": name, "width": k, "bound": bound, "tests": tests}
            print(record, time.process_time() - cpu, flush=True)
            results.append(record)
            if path == FILE or all(t["witness"] is None for t in tests):
                break
        chain.cache_clear()
    save(
        out / "result.json",
        {"runs": results, "cpu_s": time.process_time() - cpu, "wall_s": time.monotonic() - start},
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    parser.add_argument("--width", type=int, choices=(16, 32), default=16)
    args = parser.parse_args()
    run(args.out, args.width)
