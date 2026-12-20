"""Keep new combinations of core centers even when an orientation has a better choice."""

import argparse
import ctypes
import subprocess
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from bank import TURN, dual_coefficients, make_model, priorities
from rank23 import OUT, Corner, now_utc, np, prices, sha256_file, write_report

CPP = Path("experiments/r24/four.cpp")
PRIOR = OUT / "pool.npy"
RADIUS = 0.37412
EXTRA = [0, 0, 0, 0, 0, 0, 0.001, 0, 0, 0.00065, 0.00135]


def keys(pool):
    code = pool[:, 0].astype(np.int64) + TURN // 2
    for j in range(2, 6):
        code = code * 25 + pool[:, j].astype(np.int64)
    return code * 5 + pool[:, 6].astype(np.int64) + 2


def compile_kernel(directory):
    lib = Path(directory) / "four.so"
    subprocess.run(
        ["c++", "-O3", "-march=native", "-std=c++17", "-shared", "-fPIC", CPP, "-o", lib],
        check=True,
    )
    f = ctypes.CDLL(str(lib.resolve())).four
    a = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    f.argtypes = [ctypes.c_int, ctypes.c_int, a, a, a, a]
    f.restype = None
    return f


def main(out):
    out.mkdir()
    files = [
        CPP,
        PRIOR,
        Path("experiments/r15/profile.cpp"),
        Path("experiments/r23/rank23.py"),
        Path("experiments/r24/rescan.py"),
    ]
    write_report(
        out / "manifest.json",
        {
            "seed": "deterministic",
            "created_utc": now_utc(),
            "budget_cpu_s": 450,
            "threads": 6,
            "radius": RADIUS,
            "arc_allowance": EXTRA,
            "hypothesis": "Keep additional core assignments outside the previous banks",
            "sources": {str(p): sha256_file(p) for p in files},
        },
    )
    t, cpu = time.perf_counter(), time.process_time()
    m = make_model()
    p = np.ascontiguousarray(m.state.placements)
    rows = priorities(m, RADIUS)
    rows[:, 3] += EXTRA
    dual = dual_coefficients(rows)
    assert dual.shape == (6, 4)

    def batch(pos):
        if time.process_time() - cpu > 414:
            return 0, np.empty((0, 7))
        n = min(16384, TURN - pos)
        result = np.zeros((n, 4, 6))
        start = pos - TURN // 2
        scan(start, n, p, rows, dual, result)
        i, j = np.where(result[:, :, 0] < 0.192)
        return n, np.column_stack([start + i, result[i, j]])

    with tempfile.TemporaryDirectory() as d:
        scan = compile_kernel(d)
        with ThreadPoolExecutor(max_workers=6) as workers:
            parts = list(workers.map(batch, range(0, TURN, 16384)))
    all_rows = np.vstack([x for _, x in parts])
    old = np.load(PRIOR)
    pool = all_rows[~np.isin(keys(all_rows), keys(old))]
    assert len(np.unique(keys(pool))) == len(pool)
    g = Corner(400, 0.008, 800)
    cost = np.concatenate([prices(g, pool[i : i + 10000]) for i in range(0, len(pool), 10000)])
    ordered = pool[np.argsort(cost, kind="stable")]
    np.save(out / "pool.npy", ordered[:130000])
    report = {
        "angles": sum(n for n, _ in parts),
        "eligible": len(all_rows),
        "new": len(pool),
        "new_angles": len(np.setdiff1d(pool[:, 0], old[:, 0])),
        "min_price": float(cost.min()),
        "below_015": int(sum(cost < 0.15)),
        "retained": len(ordered[:130000]),
        "pool_sha256": sha256_file(out / "pool.npy"),
        "wall_s": time.perf_counter() - t,
        "cpu_s": time.process_time() - cpu,
    }
    write_report(out / "result.json", report)
    print(report, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    main(parser.parse_args().out)
