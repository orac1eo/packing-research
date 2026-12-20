"""Check control recovery and cost for the two choices of translation."""

import argparse
import json
import time
from pathlib import Path

from corner import Corner, Displaced, np
from projection import BASE, POOL, now_utc, score_file, sha256_file, write_report


def main(out):
    out.mkdir()
    start, cpu = time.perf_counter(), time.process_time()
    sample = [37611, *range(24), *range(1000, 200000, 2500)]
    sources = [
        BASE,
        POOL,
        Path("experiments/r19/slices.py"),
        Path("experiments/r23/corner.py"),
        Path(__file__).relative_to(Path.cwd()),
    ]
    write_report(
        out / "manifest.json",
        {
            "created_utc": now_utc(),
            "budget_cpu_s": 240,
            "shared": "B",
            "threads": 1,
            "seed": "deterministic",
            "frames": sample,
            "sources": {str(p): sha256_file(p) for p in sources},
        },
    )
    pool = np.load(POOL)
    grid = np.array([[p[k] for k in ("x", "y", "theta")] for p in json.loads(BASE.read_bytes())])
    reports = []
    for cls in (Displaced, Corner):
        g = cls(435, 0.0077, 875, 0, 0)
        target = (score_file(BASE).score - g.model.state.radius) * 1e6 + 0.0004
        for radius in (0.056, 0.066, 0.074):
            t = time.process_time()
            g.last = None
            results = [
                (j, *v) for j in sample for v in g.candidates(pool[j], target, radius, 100000, 3)
            ]
            report = {
                "solver": cls.__name__,
                "radius": radius,
                "cpu_s": time.process_time() - t,
                "nodes": sum(v[2] for v in results),
                "raw": sum(v[3] for v in results),
                "passed": sum(len(v[4]) for v in results),
                "control": any(
                    np.max(abs(q - grid)) < 1e-10
                    for j, _, _, _, ys in results
                    if j == 37611
                    for q in ys
                ),
            }
            reports.append(report)
            print(report, flush=True)
    write_report(
        out / "result.json",
        {
            "reports": reports,
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.perf_counter() - start,
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    main(parser.parse_args().out)
