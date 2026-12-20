"""Recover both known grids using only the printed core coordinates."""

import json
import time
from pathlib import Path

import numpy as np
from _ledger import now_utc
from geometric import check_angles
from grid36 import BASE, BEST
from paired import CORE, RUNS, SOURCE, Paired, sha256_file, write_report

from semipack.geometry import min_enclosing_circle

ALT = RUNS / "r36c_s3612/incumbents/0001.json"
INPUTS = [(1, 41233, BASE, BEST), (0, 2044, ALT, 2.948526950268147)]


def rel(p):
    z = np.rint(p * 1e6).astype(np.int64)
    z[:, :2] -= z[1, :2].copy()
    return z


def main():
    out = RUNS / "r37a_control"
    out.mkdir()
    start, cpu = time.perf_counter(), time.process_time()
    write_report(
        out / "manifest.json",
        {
            "started": now_utc(),
            "budget_cpu_s": 45,
            "hypothesis": "The two new coordinate charts recover known solutions.",
            "method": "Core-only positive control",
            "inputs": {
                str(p): sha256_file(p)
                for p in [SOURCE, BASE, ALT, Path("experiments/r37/control.py")]
            },
        },
    )
    pool = np.load(SOURCE)
    results = []
    for k, index, path, best in INPUTS:
        p = np.array([[r[j] for j in ("x", "y", "theta")] for r in json.loads(path.read_bytes())])
        anchor = pool[index]
        for spread, radius in [(470, 0.078), (380, 0.082), (550, 0.086)]:
            g = Paired(k, spread)
            base, _, _ = g.fixed(anchor)
            assert np.array_equal(rel(p)[CORE, :2], rel(base * 1e-6)[CORE, :2])
            assert np.array_equal(rel(p)[[1, 9], 2], rel(base * 1e-6)[[1, 9], 2])
            found = False
            nearest = None
            total = 0
            for _, n, h, trials in g.candidates(anchor, best + 1e-9, radius, 160000, 3, 900):
                for candidate in trials:
                    q, _areas, _ = check_angles(candidate, g.model.pairs)
                    if q is not None:
                        r = min_enclosing_circle(q[:, :2], q[:, 2])[2]
                        nearest = min(nearest or r, r)
                        found |= np.array_equal(rel(p), rel(q))
                total += h
            results.append(
                {
                    "branch": k,
                    "index": index,
                    "recovered": found,
                    "radius": radius,
                    "hits": total,
                    "best_unrounded_mec": nearest,
                    "spread": spread,
                }
            )
            print(results[-1], flush=True)
    write_report(
        out / "result.json",
        {
            "results": results,
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.perf_counter() - start,
        },
    )


if __name__ == "__main__":
    main()
