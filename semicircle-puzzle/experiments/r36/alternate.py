"""Match the supported subgraph and build a phase bank for the second packing."""

import subprocess
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from _ledger import now_utc
from bank import CPP, LIB, TURN, scan
from check_isomorphism import isomorphic
from r5_area import State, write_report
from r7_contacts import contacts
from r8_grid import Lattice
from r8_joint import read_state
from r12_search import CAP, dual_bounds
from r13c_stress import analytic_response, constraints, flexes, stresses
from stationary35 import RUNS, graph

from semipack.io import sha256_file

A = RUNS / "r35c_recenter/layout_0.json"
B = RUNS / "r35a_compare/b.json"
OUT = RUNS / "r36a_bank"
CORE = [2, 8, 11, 9]
JOINTS = [(8, 1), (11, 1), (9, 1), (8, 9), (11, 9), (2, 9)]
ORDER = [12, 1, 9, 5, 10, 11, 14, 7, 8, 6, 0, 13, 2, 4, 3]


def canonical(s: State, mirror: bool) -> State:
    p = s.placements.copy()
    if mirror:
        p = p[ORDER]
    theta = p[1, 2]
    c, u = np.cos(theta), np.sin(theta)
    p[:, :2] = (p[:, :2] - s.center) @ np.array([[c, -u], [u, c]])
    p[:, 2] -= theta
    if mirror:
        p[:, 1:] *= -1
    p[:, 2] = (p[:, 2] + np.pi) % (2 * np.pi) - np.pi
    return State(p, np.zeros(2), s.radius)


def lattice(s: State) -> Lattice:
    pairs = contacts(s.placements, 1e-4)
    return Lattice(s, pairs, 0, caps=np.full(pairs.count, CAP))


def blocks(model):
    a, scale = constraints(model, np.zeros(45))
    w = stresses(a)
    b = np.r_[model.limit / scale, -model.wall_error]
    walls = [30 + i for i, x in enumerate(model.wall_ids) if x in [1, 2, 8, 11]]
    assert model.wall_ids[np.array(walls) - 30].tolist() == [1, 1, 2, 8, 11]
    fixed = [model.edges.tolist().index(sorted(q)) for q in JOINTS]
    return a, b, w, walls, fixed


def prices(model, target):
    a, b, w, walls, fixed = blocks(model)
    rows = []
    for k in walls:
        rows.append([*model.wall_grad[k - 30, :2], 0, b[k] + target, w[k]])
    for k, (i, _) in zip(fixed, JOINTS, strict=True):
        rows.append([*a[k, 3 * i : 3 * i + 2], a[k, 29], b[k], w[k]])
    return np.array(rows)


def main():
    OUT.mkdir()
    start, cpu = time.perf_counter(), time.process_time()
    write_report(
        OUT / "manifest.json",
        {
            "hypothesis": "The core survives graph replacement.",
            "method": "Mirror, relabel and profile all signed angles",
            "budget_cpu_s": 240,
            "utc": now_utc(),
            "inputs": {str(p): sha256_file(p) for p in [A, B, Path(__file__), CPP]},
            "order": ORDER,
            "shards": 6,
        },
    )
    s = canonical(read_state(A), True)
    p = s.placements
    q = canonical(read_state(B), False).placements
    m = lattice(s)
    a, b, w, walls, fixed = blocks(m)
    _, scale = constraints(m, np.zeros(45))
    analytic = analytic_response(m, scale, w, flexes(a))
    info = {
        "radius": s.radius,
        "edges": m.edges.tolist(),
        "walls": m.wall_ids.tolist(),
        "fixed_pairs": fixed,
        "fixed_walls": walls,
        "wall_triples": len(dual_bounds(m)),
        "slopes": analytic["radius_derivative_by_mode"],
        "eigen": analytic["eigenvalues"],
        "min_stress": min(w),
        "max_residual": max(abs(b)),
        "mapping": isomorphic(graph(p), graph(q)),
        "core_deltas_micro": ((p[CORE] - q[CORE]) * 1e6).tolist(),
    }
    write_report(OUT / "geometry.json", info)
    print(info, flush=True)
    LIB.parent.mkdir(exist_ok=True, parents=True)
    if not LIB.exists():
        subprocess.run(["c++", "-O3", "-std=c++17", "-fPIC", "-shared", CPP, "-o", LIB], check=True)
    rows = prices(m, 0.37415)
    limits = np.linspace(0, TURN, 7, dtype=int) - TURN // 2

    def shard(i):
        records = []
        for pos in range(limits[i], limits[i + 1], 32768):
            data = scan(p, rows, int(pos), min(32768, limits[i + 1] - pos))
            keep = np.flatnonzero(data[:, 0] < 0.20)
            records.append(np.column_stack([keep + pos, data[keep]]))
            if time.process_time() - cpu > 232:
                break
        return np.vstack(records)

    with ThreadPoolExecutor(6) as pool:
        data = np.vstack(list(pool.map(shard, range(6))))
    best = data[np.argsort(data[:, 1], kind="stable")[:200000]]
    np.save(OUT / "pool.npy", best)
    result = {
        "eligible": len(data),
        "kept": len(best),
        "best": best[0].tolist(),
        "pool_sha256": sha256_file(OUT / "pool.npy"),
        "cpu_s": time.process_time() - cpu,
        "wall_s": time.perf_counter() - start,
    }
    print(result)
    write_report(OUT / "result.json", result)


if __name__ == "__main__":
    main()
