"""Recenter the two best alternate starts and remove the previous step box."""

import time

from _ledger import now_utc
from branch import descend
from stationary35 import RUNS, read_state, sha256_file, write_report

if __name__ == "__main__":
    from pathlib import Path

    out = RUNS / "r35c_recenter"
    out.mkdir()
    start, cpu = time.perf_counter(), time.process_time()
    files = [RUNS / "r35c_inequalities/layout_0.json", RUNS / "r35b_s3502/layout_6010.json"]
    write_report(
        out / "manifest.json",
        {
            "method": "Recentered inequality fit",
            "hypothesis": "The previous step box constrained the best alternate graph.",
            "budget_cpu_s": 32,
            "started": now_utc(),
            "inputs": {str(p): sha256_file(p) for p in files},
            "source_sha256": sha256_file(Path(__file__)),
        },
    )
    results = []
    for i, path in enumerate(files):
        s = read_state(path)
        clock = time.process_time()
        for j in range(3):
            s, trace = descend(s, clock + 15)
            print(i, j, trace, flush=True)
            results.append(trace)
            if time.process_time() >= clock + 14 or not trace["updates"]:
                break
        write_report(
            out / f"layout_{i}.json",
            {"placements": s.placements.tolist(), "center": s.center.tolist(), "radius": s.radius},
        )
    write_report(
        out / "result.json",
        {
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.perf_counter() - start,
            "results": results,
        },
    )
