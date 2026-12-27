"""Separate the cost of building the shell coordinates from enumerating them."""

import cProfile
import pstats
import time
from pathlib import Path

import numpy as np
from _ledger import now_utc
from pilot40 import BEST, CPP, ROOT, RUNS, Shell, sha256_file, write_report


def main():
    out = RUNS / "r41b_profile"
    out.mkdir()
    bank = ROOT / "periodic1.npy"
    files = [bank, CPP, Path("experiments/r41/profile41.py"), Path("experiments/r38/curved.py")]
    write_report(
        out / "manifest.json",
        {
            "started": now_utc(),
            "budget_cpu_s": 20,
            "method": "Profile previous solver",
            "hypothesis": "Inner loop accounts for at least half of the cost.",
            "inputs": {str(f): sha256_file(f) for f in files},
        },
    )
    start, cpu = time.perf_counter(), time.process_time()
    pool = np.load(bank)[:12000]
    g = Shell(1, 390, 1150)
    g.pad[:] = 0.0028
    g.pad[g.fixed_pairs] = 0.00035
    profiler = cProfile.Profile()
    nodes = 0
    profiler.enable()
    for row in pool[np.argsort(pool[:, 0])[:1000]]:
        for _, n, _, _ in g.candidates(row[:10], BEST - 1e-10, 0.069, 100000, 2, 1450):
            nodes += n
    profiler.disable()
    stats = pstats.Stats(profiler)
    times = {
        name: val[3]
        for (file, line, name), val in stats.stats.items()
        if name in ("setup", "fixed", "unimodular", "candidates", "solve", "compile_solver")
        and "experiments/" in file
    }
    report = {
        "cpu_s": time.process_time() - cpu,
        "wall_s": time.perf_counter() - start,
        "nodes": nodes,
        "frames": 1000,
        "cumulative_s": times,
    }
    write_report(out / "result.json", report)
    print(report)
    stats.strip_dirs().sort_stats("time").print_stats(10)


if __name__ == "__main__":
    main()
