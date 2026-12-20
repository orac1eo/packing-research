"""Minimize the five-center linear price over center translations, then sort frames."""

import ctypes
import hashlib
import json
import subprocess
import time
from itertools import combinations
from pathlib import Path

from _ledger import now_utc
from r14c import THREAD_ENV, TURN, make_model, np, priorities, sha256_file, write_report

ROOT = Path("experiments/runs/r15a_bank")
CPP = Path("experiments/r15/profile.cpp")
LIB = Path(".cache/semipack") / f"translation_{sha256_file(CPP)[:16]}.so"
RADIUS = 0.36334


def dual_coefficients(rows):
    normals = rows[:5, :2]
    weights = rows[:5, 4]
    coeff = []
    for pair in combinations(range(5), 2):
        values = np.linalg.solve(normals[list(pair)].T, weights @ normals)
        if min(values) >= 0:
            residual = weights.copy()
            residual[list(pair)] -= values
            coeff.append([residual[:2] @ rows[:2, 3], *residual[2:]])
    return np.array(coeff)


def scan(poses, rows, start, size):
    dual = dual_coefficients(rows)
    if poses.shape != (15, 3) or rows.shape != (11, 5) or dual.shape != (6, 4):
        raise ValueError("Unexpected wall model")
    data = np.zeros((size, 6))
    profile = ctypes.CDLL(str(LIB.resolve())).profile
    a = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    profile.argtypes = [ctypes.c_int, ctypes.c_int, a, a, a, a]
    profile.restype = None
    profile(start, size, poses, rows, dual, data)
    return data


def generate():
    from concurrent.futures import ThreadPoolExecutor

    ROOT.mkdir()
    cfg = {
        "seed": "deterministic",
        "radius": RADIUS,
        "shards": 6,
        "budget_s_per_shard": 300,
        "threads": THREAD_ENV,
        "frames": TURN,
    }
    write_report(
        ROOT / "manifest.json",
        {
            "run_id": ROOT.name,
            "created_utc": now_utc(),
            "config": cfg,
            "config_sha256": hashlib.sha256(json.dumps(cfg, sort_keys=True).encode()).hexdigest(),
            "scripts": {
                str(p): sha256_file(p)
                for p in [CPP, Path("experiments/r15/bank.py"), Path("experiments/r14c.py")]
            },
        },
    )
    LIB.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(["c++", "-O3", "-std=c++17", "-fPIC", "-shared", CPP, "-o", LIB], check=True)
    model = make_model()
    rows = priorities(model, RADIUS)
    poses = np.ascontiguousarray(model.state.placements)
    wall, cpu = time.perf_counter(), time.process_time()
    bounds = np.linspace(0, TURN, 7, dtype=int) - TURN // 2

    def piece(i):
        start = time.perf_counter()
        parts = []
        for pos in range(bounds[i], bounds[i + 1], 32768):
            if time.perf_counter() - start > 290:
                break
            parts.append(scan(poses, rows, pos, min(32768, bounds[i + 1] - pos)))
        part = np.vstack(parts)
        ids = np.flatnonzero(part[:, 0] < 0.20)
        print(i, len(part), len(ids), time.perf_counter() - start, flush=True)
        return np.column_stack([ids + bounds[i], part[ids]]), len(part)

    with ThreadPoolExecutor(max_workers=6) as executor:
        shards = list(executor.map(piece, range(6)))
    data = np.vstack([s[0] for s in shards])
    order = np.argsort(data[:, 1], kind="stable")[:200000]
    np.save(ROOT / "pool.npy", data[order])
    report = {
        "frames": sum(s[1] for s in shards),
        "retained": len(order),
        "admissible": len(data),
        "range": [float(data[order[0], 1]), float(data[order[-1], 1])],
        "pool_sha256": sha256_file(ROOT / "pool.npy"),
        "search_wall_s": time.perf_counter() - wall,
        "search_cpu_s": time.process_time() - cpu,
    }
    write_report(ROOT / "result.json", report)
    print(report)


if __name__ == "__main__":
    generate()
