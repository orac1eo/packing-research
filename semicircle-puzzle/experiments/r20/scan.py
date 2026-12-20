"""Search an extended window on evenly interleaved angles, keeping the cheapest new tuple."""

import ctypes
import subprocess
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from _ledger import now_utc
from bank import (
    RADIUS,
    TURN,
    dual_coefficients,
    make_model,
    np,
    priorities,
    sha256_file,
    write_report,
)

OUT = Path("experiments/runs/r20a_tube")
CPP = Path("experiments/r20/tube.cpp")
STRIDE = 48


def compile_kernel(exe):
    subprocess.run(
        [
            "c++",
            "-std=c++17",
            "-O3",
            "-march=native",
            "-Wall",
            "-Wextra",
            "-fPIC",
            "-shared",
            CPP,
            "-o",
            exe,
        ],
        check=True,
    )
    kernel = ctypes.CDLL(str(exe)).tube
    ptr = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    kernel.argtypes = [ctypes.c_int] * 3 + [ptr] * 4
    kernel.restype = None
    return kernel


def main():
    OUT.mkdir()
    files = [
        CPP,
        Path("experiments/r20/scan.py"),
        Path("experiments/r15/profile.cpp"),
        Path("experiments/r15/bank.py"),
        Path("experiments/r14c.py"),
        Path("experiments/runs/r9b_angles/joint.json"),
    ]
    write_report(
        OUT / "manifest.json",
        {
            "created_utc": now_utc(),
            "budget_cpu_s": 960,
            "workers": 6,
            "seed": "deterministic",
            "hypothesis": "Moving along slack (1,11) gives new core choices below 0.15",
            "stride": STRIDE,
            "target": RADIUS,
            "price_cap": 0.165,
            "scripts": {str(p): sha256_file(p) for p in files},
        },
    )
    g = make_model()
    p = np.ascontiguousarray(g.state.placements)
    rows = priorities(g, RADIUS)
    dual = dual_coefficients(rows)
    assert dual.shape == (6, 4) and rows.shape == (11, 5) and p.shape == (15, 3)
    with tempfile.TemporaryDirectory() as tmp:
        kernel = compile_kernel(Path(tmp) / "tube.so")
        start, cpu = time.perf_counter(), time.process_time()

        def piece(offset):
            if time.process_time() - cpu > 943:
                return 0, np.empty((0, 11))
            count = min(4096, (TURN - offset + STRIDE - 1) // STRIDE)
            data = np.zeros((count, 10))
            kernel(offset - TURN // 2, STRIDE, count, p, rows, dual, data)
            ids = np.flatnonzero(data[:, 0] < 0.165)
            return count, np.column_stack([offset - TURN // 2 + ids * STRIDE, data[ids]])

        checked = 0
        chunks = []
        with ThreadPoolExecutor(max_workers=6) as executor:
            jobs = (k for j in range(STRIDE) for k in range(j, TURN, 4096 * STRIDE))
            for i, (n, a) in enumerate(executor.map(piece, jobs)):
                checked += n
                if len(a):
                    chunks.append(a)
                if i % 48 == 0:
                    write_report(
                        OUT / "progress.json",
                        {
                            "checked": checked,
                            "retained": sum(map(len, chunks)),
                            "cpu_s": time.process_time() - cpu,
                        },
                    )
    data = np.vstack(chunks)
    pool = data[np.argsort(data[:, 1], kind="stable")]
    np.save(OUT / "pool.npy", pool)
    report = {
        "tested": checked,
        "retained": len(pool),
        "min": float(pool[0, 1]),
        "counts": {str(h): int(sum(pool[:, 1] < h)) for h in (0.10, 0.12, 0.14, 0.15, 0.16)},
        "pool_sha256": sha256_file(OUT / "pool.npy"),
        "search_cpu_s": time.process_time() - cpu,
        "search_wall_s": time.perf_counter() - start,
    }
    write_report(OUT / "result.json", report)
    print(report)


if __name__ == "__main__":
    main()
