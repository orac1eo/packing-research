"""Calibrate the size of the residual ball from two independent known grids."""

import json
import time
from pathlib import Path

import numpy as np
from _ledger import now_utc
from control import INPUTS, rel
from paired import RUNS, SOURCE, sha256_file, write_report
from release39 import CPP, DRIVER, Released

OUT = RUNS / "r39a_recovery"
SETTINGS = [(245, 0.78, 0.083), (310, 0.60, 0.082), (360, 0.95, 0.095)]


def main():
    OUT.mkdir()
    t, cpu = time.perf_counter(), time.process_time()
    write_report(
        OUT / "manifest.json",
        {
            "method": "Orientation-only grid recovery",
            "hypothesis": "Both controls are recoverable without giving the search any printed centers.",
            "started": now_utc(),
            "budget_cpu_s": 90,
            "settings": SETTINGS,
            "inputs": {
                str(p): sha256_file(p)
                for p in [
                    DRIVER,
                    CPP,
                    SOURCE,
                    Path("experiments/r39/control39.py"),
                    *[s[2] for s in INPUTS],
                ]
            },
        },
    )
    records = []
    for branch, index, path, score in INPUTS:
        angle = int(np.load(SOURCE, mmap_mode="r")[index, 0])
        expected = np.array(
            [[p[j] for j in ("x", "y", "theta")] for p in json.loads(path.read_bytes())]
        )
        for spread, weight, radius in SETTINGS:
            g = Released(branch, spread, weight)
            for tilt, n, total, cores, poses in g.explore(
                angle, score + 1e-9, radius, 160000, 3, 900
            ):
                matches = [rel(p) == rel(expected) for p in poses]
                record = {
                    "branch": branch,
                    "angle": angle,
                    "weight": weight,
                    "tilt": tilt,
                    "nodes": n,
                    "core_count": total,
                    "leaves": len(poses),
                    "exact": any(m.all() for m in matches),
                    "centers": any(m[:, :2].all() for m in matches),
                }
                print(record, flush=True)
                records.append(record)
    write_report(
        OUT / "result.json",
        {"records": records, "cpu_s": time.process_time() - cpu, "wall_s": time.perf_counter() - t},
    )


if __name__ == "__main__":
    main()
