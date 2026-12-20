"""Bound the change in quadratic contact costs at each partially assigned grid."""

import ctypes
import json
import subprocess
import tempfile
import time
from functools import lru_cache
from pathlib import Path

import numpy as np
from _ledger import now_utc
from control import INPUTS, rel
from geometric import check_angles
from grid36 import LEADER
from paired import RUNS, SOURCE, Paired, sha256_file, write_report
from pose import FREE
from slices import THREE

CPP = Path("experiments/r38/curved.cpp")
DATA = RUNS / "r37a_corrected/result.json"
N = 31
SCALE = 400


@lru_cache
def compile_solver():
    dst = Path(".cache/semipack") / f"curve_{sha256_file(CPP)[:16]}.so"
    dst.parent.mkdir(exist_ok=True, parents=True)
    if not dst.exists():
        with tempfile.NamedTemporaryFile(dir=dst.parent, delete=False) as f:
            tmp = Path(f.name)
        subprocess.run(
            ["c++", "-std=c++17", "-O3", "-march=native", "-fPIC", "-shared", CPP, "-o", tmp],
            check=True,
        )
        tmp.replace(dst)
    lib = ctypes.CDLL(str(dst.resolve())).curved
    a = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    lib.argtypes = [a] * 6 + [
        ctypes.c_int,
        ctypes.c_int,
        ctypes.c_double,
        ctypes.c_double,
        a,
        ctypes.POINTER(ctypes.c_int),
    ]
    lib.restype = ctypes.c_int
    return lib


def tensor(branch, trust):
    data = json.loads(DATA.read_bytes())["charts"][branch]["sample"]
    x, y = np.array([d["t"] for d in data]).T / SCALE
    costs = np.array([d["slack"][:30] for d in data])
    design = np.column_stack([x * x, 2 * x * y, y * y])
    a, b, c = np.linalg.lstsq(design, costs, rcond=None)[0]
    neg = np.maximum(0, 0.5 * (np.hypot(a - c, 2 * b) - a - c))
    return np.column_stack([a, b, c, neg, neg * (trust / SCALE) ** 2])


def solve(r, z, G, room, motion, quad, limit, radius, trust):
    args = (r, z, G.T, room, motion, quad)
    shapes = [(N, N), (N,), (N, 85), (85,), (N + 1, 2), (30, 5)]
    if any(a.shape != s or not np.isfinite(a).all() for a, s in zip(args, shapes, strict=True)):
        raise ValueError("Invalid projection")
    out = np.empty((512, N))
    nodes = ctypes.c_int()
    size = compile_solver()(
        *[np.ascontiguousarray(a, dtype=float) for a in args],
        limit,
        len(out),
        radius,
        trust / SCALE,
        out,
        ctypes.byref(nodes),
    )
    return out[:size], nodes.value


class Curved(Paired):
    def __init__(self, k, spread=300, trust=820):
        super().__init__(k, spread)
        self.trust = trust
        self.quad = tensor(k, trust)
        self.pad = np.full(30, 0.0018)
        self.pad[self.fixed_pairs] = 0.00035

    def candidates(self, anchor, target, radius, limit, count, reuse):
        base, steps, T, z, G, room = self.setup(anchor, target, count, reuse)
        _, x, D = self.fixed(anchor)
        projection = self.modes.T / SCALE
        move = self.lift @ self.transform
        r = T[:N, :N]
        derivative = np.linalg.solve(r.T, (projection @ D @ move).T)
        for k, goal in enumerate(z[:, :N]):
            center = projection @ (x + steps[k] * D[:, THREE]) + goal @ derivative
            motion = np.vstack((derivative, center))
            hits, nodes = solve(
                r, goal, G[:, :N], room[k], motion, self.quad, limit, radius, self.trust
            )
            trials = np.tile(base, (len(hits), 1, 1))
            if len(hits):
                trials.reshape(-1, 45)[:, FREE] += hits @ move.T
                trials[:, 3, 2] += steps[k]
            yield k, nodes, len(hits), trials / 1e6


def main():
    out = RUNS / "r38a_control"
    out.mkdir()
    start, cpu = time.perf_counter(), time.process_time()
    write_report(
        out / "manifest.json",
        {
            "started": now_utc(),
            "method": "Nonlinear cut calibration",
            "budget_cpu_s": 120,
            "hypothesis": "Quadratic cuts retain known solutions and remove spurious grids.",
            "inputs": {
                str(p): sha256_file(p)
                for p in [CPP, DATA, SOURCE, Path("experiments/r38/curved.py")]
            },
        },
    )
    anchor = np.load(SOURCE)
    records = []
    for k, index, path, score in [*INPUTS, (0, 10778, RUNS / "r36b_replay/trial.json", LEADER)]:
        expected = np.array(
            [[r[j] for j in ("x", "y", "theta")] for r in json.loads(path.read_bytes())]
        )
        for cls in [Paired, Curved]:
            g = cls(k, 300)
            for rad in [0.063, 0.071, 0.078]:
                record = {
                    "graph": k,
                    "index": index,
                    "method": cls.__name__,
                    "radius": rad,
                    "nodes": 0,
                    "pass": 0,
                    "same": False,
                    "leaves": 0,
                }
                for _, nodes, h, trials in g.candidates(
                    anchor[index], score + 1e-9, rad, 160000, 3, 950
                ):
                    record["nodes"] += nodes
                    record["leaves"] += h
                    for p in trials:
                        q, _, _ = check_angles(p, g.model.pairs)
                        record["same"] |= np.array_equal(rel(p), rel(expected))
                        record["pass"] += int(q is not None)
                records.append(record)
                print(record, flush=True)
    write_report(
        out / "result.json",
        {
            "records": records,
            "wall_s": time.perf_counter() - start,
            "cpu_s": time.process_time() - cpu,
        },
    )


if __name__ == "__main__":
    main()
