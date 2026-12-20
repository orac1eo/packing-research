"""Exhaust simultaneous one-step changes with rational wall cuts and pinned pair masks."""

from __future__ import annotations

import json
import math
import time
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path

from _ledger import SCORER_COMMIT, now_utc
from r5_area import write_report
from r12_certificate import SCALE, TERMS, normal
from r15_support import FILE, SHA
from semicircle_packing.config import OVERLAP_TOL
from semicircle_packing.geometry import Semicircle, semicircle_polygon

from semipack.io import sha256_file

WALL = (1, 1, 0, 2, 4, 5, 6, 7, 8, 11, 12)
M = 10**15
MICRO = 10**6
BOUND = Q("2.94852693159900")
TRIG_ERROR = Q(TERMS // 2 + 2, SCALE)
DELTAS = list(product((-1, 0, 1), repeat=3))
OUT = Path("experiments/runs/r16a_box")
cached_normal = lru_cache(maxsize=None)(normal)


def wall_cut(x, y, t, n, side):
    """Lower bound for n dot a point of this half disk, in M-scaled microunits."""
    a, b = n
    c, s = cached_normal(Q(t, MICRO))
    error = (abs(a) + abs(b)) * TRIG_ERROR
    if side:
        contribution = side * (b * c - a * s) - error
    else:
        if a * c + b * s - error <= 0:
            raise ValueError("Support direction left a curved boundary")
        # The radial point gives norm(n) >= dot(n,n)/M.
        contribution = Q(a * a + b * b, M)
    return a * x + b * y + math.floor(MICRO * contribution)


def det(u, v):
    return u[0] * v[1] - v[0] * u[1]


def triples(normals):
    for i, j, k in combinations(range(len(normals)), 3):
        a, b, c = normals[i], normals[j], normals[k]
        w = det(b, c), det(c, a), det(a, b)
        if max(w) < 0:
            w = tuple(-x for x in w)
        if min(w) > 0:
            yield (i, j, k), w


def projections(poses):
    normals = []
    lower = []
    for z, i in enumerate(WALL):
        x, y, t = poses[i][13]
        side = (1, -1)[z] if z < 2 else 0
        phi = t / MICRO
        u = x / MICRO - side * math.sin(phi) - 1.85374353e-5
        v = y / MICRO + side * math.cos(phi) + 7.06315676e-5
        length = math.hypot(u, v)
        n = (round((M - 4) * u / length), round((M - 4) * v / length))
        if n[0] ** 2 + n[1] ** 2 > M * M:
            raise ValueError("Unscaled support")
        normals.append(n)
        lower.append([wall_cut(*p, n, side) for p in poses[i]])
    return normals, lower


def masks(poses, pairs):
    polys = [
        [semicircle_polygon(Semicircle(*(v / MICRO for v in p))) for p in row] for row in poses
    ]
    tables = []
    margin = 1.0
    for i, j in pairs:
        rows = [0] * 27
        for a, p in enumerate(polys[i]):
            for b, q in enumerate(polys[j]):
                area = p.intersection(q).area
                margin = min(margin, abs(area - OVERLAP_TOL))
                if area <= OVERLAP_TOL:
                    rows[a] |= 1 << b
        tables.append((i, j, rows))
    return tables, margin


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask -= bit


def solve(tables, normals, lower, bound):
    cuts = [(ids, w, math.floor(bound * M * MICRO * sum(w))) for ids, w in triples(normals)]
    counts = Counter()

    def visit(d):
        counts["nodes"] += 1
        while True:
            prev = d.copy()
            for i, j, rows in tables:
                keep = 0
                for a in bits(d[i]):
                    if rows[a] & d[j]:
                        keep |= rows[a]
                    else:
                        d[i] ^= 1 << a
                d[j] &= keep
                if not d[j]:
                    counts["pair_prunes"] += 1
                    return None
            least = [min(row[a] for a in bits(d[i])) for row, i in zip(lower, WALL, strict=True)]
            for ids, w, cap in cuts:
                left = cap - sum(w[h] * least[z] for h, z in enumerate(ids))
                if left < 0:
                    counts["wall_prunes"] += 1
                    return None
                for h, z in enumerate(ids):
                    i = WALL[z]
                    threshold = least[z] + left // w[h]
                    for a in bits(d[i]):
                        if lower[z][a] > threshold:
                            d[i] ^= 1 << a
                    if not d[i]:
                        counts["wall_prunes"] += 1
                        return None
            if d == prev:
                break
        choices = [(mask.bit_count(), i) for i, mask in enumerate(d) if mask.bit_count() > 1]
        if not choices:
            return [m.bit_length() - 1 for m in d]
        _, i = min(choices)
        for a in bits(d[i]):
            child = d.copy()
            child[i] = 1 << a
            result = visit(child)
            if result is not None:
                return result
        return None

    witness = visit([(1 << 27) - 1] * 15)
    return {"witness": witness, "counts": counts, "cuts": len(cuts)}


def main():
    if sha256_file(FILE) != SHA:
        raise ValueError("Wrong grid")
    pairs = json.loads(Path("experiments/r13c_stress.json").read_text())["pairs"]
    poses = []
    for obj in json.loads(FILE.read_text(), parse_float=Q):
        row = [obj[k] * MICRO for k in ("x", "y", "theta")]
        if any(int(x) != x for x in row):
            raise ValueError("Off-grid pose")
        poses.append([tuple(int(x) + y for x, y in zip(row, d, strict=True)) for d in DELTAS])
    OUT.mkdir()
    write_report(
        OUT / "manifest.json",
        {
            "created_utc": now_utc(),
            "seed": "deterministic",
            "source_sha256": SHA,
            "scorer_commit": SCORER_COMMIT,
            "script_sha256": sha256_file(Path(__file__)),
            "bound": str(BOUND),
            "budget_s": 240,
            "pairs": pairs,
        },
    )
    wall, cpu = time.perf_counter(), time.process_time()
    normals, lower = projections(poses)
    tables, margin = masks(poses, pairs)
    if not all(row[13] & (1 << 13) for _, _, row in tables):
        raise ValueError("Input is absent from compatibility tables")
    write_report(OUT / "proof.json", {"normals": normals, "lower": lower, "tables": tables})
    result = solve(tables, normals, lower, BOUND)
    report = result | {
        "closest_to_area_threshold": margin,
        "search_wall_s": time.perf_counter() - wall,
        "search_cpu_s": time.process_time() - cpu,
    }
    write_report(OUT / "result.json", report)
    print(report)


if __name__ == "__main__":
    main()
