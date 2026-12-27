"""Measure fixed-contact model error on historical grids against full polygons."""

import time

import numpy as np
from angles42 import read_grid
from bias43 import NEAR
from control import rel
from diagnose import chart
from domains43 import COORDS, HERE, polytope
from filter43 import contains
from paired import CORE, RUNS, write_report
from pilot41 import BASE, Shell
from r5_area import exact_areas
from r13c_stress import constraints
from recover40 import controls
from scan43 import LIMIT, PAD, manifest

OUT = RUNS / "r43c_contacts"


def main():
    samples = [(k, p) for k, p, _ in controls()] + [
        (1, BASE),
        (0, NEAR),
        (0, RUNS / "r42a_recover/trial_054.json"),
    ]
    files = [HERE / "contacts43.py", HERE / "domains43.py", *[f for _, f in samples]]
    manifest(
        OUT,
        "Matched fixed-contact residuals",
        "The fixed-pose approximation misses a near-active contact outside the reserve.",
        35,
        files,
        pad=PAD,
    )
    start, cpu = time.perf_counter(), time.process_time()
    tests = []
    for k in [0, 1]:
        g = Shell(k)
        _, v = polytope(g, LIMIT, PAD)
        _, scale = constraints(g.model, np.zeros(45))
        data = np.load(RUNS / f"r43c_scan{k}/projected.npy")
        for graph, path in samples:
            if graph != k:
                continue
            p = read_grid(path)
            z = rel(p)
            row = np.r_[z[1, 2], z[CORE, :2].ravel(), z[9, 2]]
            x = chart(g, p)
            ids = g.fixed_pairs
            actual = (1e-6 - exact_areas(p, g.model.pairs)[ids]) * 1e6 / scale[ids]
            fit = g.b[ids] - g.a[np.ix_(ids, COORDS[:9])] @ x[COORDS[:9]]
            full = g.b[ids] - g.a[ids, :45] @ x
            tests.append(
                {
                    "file": str(path),
                    "branch": k,
                    "indices": ids,
                    "projected": bool(contains(data, row[None])[0]),
                    "abs_error": float(abs(fit - actual).max()),
                    "full_abs_error": float(abs(full - actual).max()),
                    "actual": actual.tolist(),
                    "fit": fit.tolist(),
                    "full": full.tolist(),
                    "angle8": float(x[26]),
                    "max_step": float(abs(x[COORDS[:9]]).max()),
                    "max_approx_step": float(abs(v).max()),
                }
            )
    result = {
        "cases": tests,
        "cpu_s": time.process_time() - cpu,
        "wall_s": time.perf_counter() - start,
    }
    write_report(OUT / "result.json", result)
    for t in tests:
        print(t["file"], t["abs_error"], t["full_abs_error"], t["projected"])


if __name__ == "__main__":
    main()
