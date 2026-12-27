"""Explore involutive radial reflections via a spanning forest of pair conflicts."""

from __future__ import annotations

import json
import time
from hashlib import sha256
from pathlib import Path

import numpy as np
from _ledger import now_utc

from semipack.geometry import PairTable, pair_clearance

RUNS = Path("experiments/runs")
OUT = RUNS / "r43b_sweep"
SOURCES = {
    "12": Path("solutions/round12_continuous.json"),
    **{f"36{k}": RUNS / f"r36a_strict/{k}.json" for k in "ab"},
    **{f"35{k}": RUNS / f"r35a_compare/{k}.json" for k in "ab"},
}
T = PairTable.upper(15)
CROSS = PairTable(T.i, T.j + 15)


def save(path, value):
    with path.open("x") as f:
        json.dump(value, f, indent=2)
        f.write("\n")


def start(out, budget, hypothesis, method, files, **params):
    out.mkdir()
    paths = [
        Path("src/semipack/geometry.py"),
        Path("experiments/r12_certificate.py"),
        *sorted(Path("experiments/r43b").glob("*.py")),
        *files,
    ]
    save(
        out / "manifest.json",
        {
            "created_utc": now_utc(),
            "seed": "deterministic",
            "threads": 1,
            "budget_cpu_s": budget,
            "method": method,
            "hypothesis": hypothesis,
            "sources": {str(p): sha256(p.read_bytes()).hexdigest() for p in paths},
            **params,
        },
    )


def load(path):
    data = json.loads(path.read_bytes())
    if isinstance(data, dict):
        z = np.array(data["placements"])
        z[:, :2] -= data["center"]
        return z
    return np.array([[p[key] for key in ("x", "y", "theta")] for p in data])


def reflected(z, axis):
    c, s = np.cos(2 * axis), np.sin(2 * axis)
    p = z.copy()
    p[:, :2] = z[:, :2] @ np.array([[c, s], [s, -c]])
    p[:, 2] = 2 * axis - z[:, 2]
    return p


def distances(z, axis):
    p = np.vstack((reflected(z, axis), z))
    return pair_clearance(p[:, :2], p[:, 2], CROSS)


def components(edges):
    masks = [1 << i for i in range(15)]
    for i, j in edges:
        if masks[i] == masks[j]:
            continue
        m = masks[i] | masks[j]
        for k in range(15):
            if m & (1 << k):
                masks[k] = m
    return tuple(sorted(set(masks)))


def groups(masks):
    return [[j for j in range(15) if m & (1 << j)] for m in masks]


def graph(v, limit):
    k = np.flatnonzero(v < limit)
    return components(zip(T.i[k].tolist(), T.j[k].tolist(), strict=True))


def scan(z, depth):
    stack = [(0.0, np.pi, 0)]
    open_cases = {}
    nodes = 0
    while stack:
        lo, hi, d = stack.pop()
        nodes += 1
        axis = (lo + hi) * 0.5
        dist = distances(z, axis)
        g = graph(dist, -3.1 * (hi - lo))
        if len(g) == 1:
            continue
        actual = graph(dist, 0)
        if d >= depth or g == actual:
            key = (g, actual)
            if key not in open_cases:
                open_cases[key] = {
                    "first": lo,
                    "last": hi,
                    "axis": axis,
                    "count": 0,
                    "width": 0.0,
                    "possible": groups(g),
                    "midpoint": groups(actual),
                }
            rec = open_cases[key]
            rec["count"] += 1
            rec["last"] = hi
            rec["width"] += hi - lo
            continue
        stack.extend([(axis, hi, d + 1), (lo, axis, d + 1)])
    return {"nodes": nodes, "cases": list(open_cases.values())}


def main():
    t, cpu = time.perf_counter(), time.process_time()
    start(
        OUT,
        30,
        "Adaptive axis scans reveal additional viable reflected subsets.",
        "Midpoint signed clearance and approximate motion bounds",
        SOURCES.values(),
        depth=44,
    )
    result = {}
    for key, path in SOURCES.items():
        result[key] = scan(load(path), 44)
        print(key, result[key], flush=True)
    result.update(cpu_s=time.process_time() - cpu, wall_s=time.perf_counter() - t)
    save(OUT / "result.json", result)


if __name__ == "__main__":
    main()
