"""Check mixed-integer feasibility after substituting the prescribed support."""

import argparse
import time
from pathlib import Path

import numpy as np
from blocks import TARGET, Slices, ablations, linear_problem, now_utc, sha256_file, write_report
from companions import COORDS, FIVE
from scipy.optimize import Bounds, LinearConstraint, milp


def main(out: Path):
    start, cpu = time.perf_counter(), time.process_time()
    out.mkdir()
    checks = ("release_10", "AB", "BC")
    write_report(
        out / "manifest.json",
        {
            "created_utc": now_utc(),
            "seed": "deterministic",
            "threads": 1,
            "mip_limit_s": 6,
            "checks": checks,
            "source": "experiments/runs/r22_projection/blocks/manifest.json",
            "sha256": sha256_file(Path(__file__)),
        },
    )
    rows, rhs = linear_problem(Slices(455, 0.008, 950), float(TARGET))
    # The first 41 rows are the physical contact and containment constraints.
    # Use the original box directly in place of the motion epigraph.
    keep = np.delete(np.arange(len(COORDS)), FIVE)
    data = rows[:41, np.r_[keep, 31, 32]]
    b = rhs[:41] - rows[:41, FIVE[0]]
    limit = np.r_[np.full(len(keep), 1200), np.inf, np.inf]
    report = {}
    for label in checks:
        bodies = dict(ablations())[label]
        mask = np.r_[np.isin(COORDS[keep] // 3, bodies), False, False]
        r = milp(
            np.zeros(len(limit)),
            integrality=mask,
            bounds=Bounds(-limit, limit),
            constraints=LinearConstraint(data, ub=b),
            options={"time_limit": 6},
        )
        report[label] = r.message
        print(label, r.message, flush=True)
    write_report(
        out / "result.json",
        {
            "checks": report,
            "wall_s": time.perf_counter() - start,
            "cpu_s": time.process_time() - cpu,
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    main(parser.parse_args().out)
