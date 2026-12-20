"""Compute a runner-up assignment without moving the angular frame."""

import argparse
import ctypes
import subprocess
import tempfile
import time
from pathlib import Path

from _ledger import now_utc
from bank import RADIUS, dual_coefficients, make_model, np, priorities, sha256_file, write_report
from search import POOL

CPP = Path("experiments/r18/alternate.cpp")
OUT = Path("experiments/runs/r18a_alternate")


def alternatives(pool):
    with tempfile.TemporaryDirectory() as tmp:
        lib = Path(tmp) / "alternate.so"
        subprocess.run(["c++", "-O3", "-std=c++17", "-fPIC", "-shared", CPP, "-o", lib], check=True)
        fn = ctypes.CDLL(str(lib)).alternatives
        a = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
        fn.argtypes = [ctypes.c_int] + [a] * 5
        fn.restype = None
        model = make_model()
        rows = priorities(model, RADIUS)
        dual = dual_coefficients(rows)
        if pool.shape != (len(pool), 7) or rows.shape != (11, 5) or dual.shape != (6, 4):
            raise ValueError("Wrong profile dimension")
        result = np.zeros((len(pool), 6))
        fn(len(pool), np.ascontiguousarray(pool), model.state.placements, rows, dual, result)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory", type=Path, default=OUT)
    out = parser.parse_args().directory
    out.mkdir()
    sources = [
        CPP,
        Path("experiments/r18/alternate.py"),
        Path("experiments/r15/profile.cpp"),
        Path("experiments/r15/bank.py"),
        POOL,
    ]
    write_report(
        out / "manifest.json",
        {
            "created_utc": now_utc(),
            "budget_cpu_s": 120,
            "seed": "deterministic",
            "source": {str(p): sha256_file(p) for p in sources},
        },
    )
    start, cpu = time.perf_counter(), time.process_time()
    pool = np.load(POOL)
    result = alternatives(pool)
    ids = np.flatnonzero(result[:, 0] < 0.2)
    if np.any(result[ids, 0] < pool[ids, 1] - 1e-9) or np.any(
        np.all(result[ids, 1:] == pool[ids, 2:], axis=1)
    ):
        raise ValueError("Profile comparison failed")
    keep = ids[np.argsort(result[ids, 0], kind="stable")]
    data = np.column_stack([pool[keep, 0], result[keep]])
    np.save(out / "pool.npy", data)
    report = {
        "tested": len(pool),
        "eligible": len(keep),
        "pool_sha256": sha256_file(out / "pool.npy"),
        "min_price": float(data[0, 1]) if len(data) else None,
        "counts_below": {
            str(t): int((data[:, 1] < t).sum()) for t in [0.12, 0.14, 0.16, 0.18, 0.2]
        },
        "search_cpu_s": time.process_time() - cpu,
        "search_wall_s": time.perf_counter() - start,
    }
    print(report)
    write_report(out / "result.json", report)


if __name__ == "__main__":
    main()
