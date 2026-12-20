"""Compare physical rechecks and quadratic decisions on the same archived frames."""

import argparse
import json
import time
from pathlib import Path

from geometric import Geometric, np
from nearby import BEST
from projection import BASE, POOL, now_utc, sha256_file, write_report

from semipack.caps import ContactPatches
from semipack.geometry import min_enclosing_circle


def main(out):
    out.mkdir()
    indices = [37611, *range(384)]
    sources = [
        BASE,
        POOL,
        Path("experiments/r24/geometric.py"),
        Path("experiments/r24/controls.py"),
        Path("experiments/r19/slices.py"),
    ]
    write_report(
        out / "manifest.json",
        {
            "created_utc": now_utc(),
            "budget_cpu_s": 120,
            "threads": 1,
            "seed": "deterministic",
            "sample": indices,
            "hypothesis": "Direct polygon checks recover placements rejected by the fitted inequalities",
            "sources": {str(p): sha256_file(p) for p in sources},
        },
    )
    t, cpu = time.perf_counter(), time.process_time()
    grid = np.array([[p[k] for k in ("x", "y", "theta")] for p in json.loads(BASE.read_bytes())])
    pool = np.load(POOL)
    g = Geometric(455, 0.0072, 880, 0, 0)
    report = {"tested": 0, "raw": 0, "recovered_control": False, "area_pass": 0, "smaller": 0}
    target = (BEST - g.model.state.radius) * 1e6 + 0.0004
    for j in indices:
        if time.process_time() - cpu > 100:
            break
        report["tested"] += 1
        for branch, n, raw, trials in g.candidates(pool[j], target, 0.076, 130000, 3):
            report["raw"] += raw
            for q in trials:
                report["recovered_control"] |= bool(np.max(abs(q - grid)) < 1e-10)
                report["area_pass"] += 1
                report["smaller"] += int(min_enclosing_circle(q[:, :2], q[:, 2])[2] < BEST - 1e-12)
    changes = {}
    for dt in range(-8, 9):
        variant = grid.copy()
        variant[8, 2] += dt * 1e-6
        areas = ContactPatches(variant, g.model.pairs, 1e-7).areas(variant)
        changes[dt] = areas[[3, 21]].tolist()
    report.update(
        angle8=changes,
        wall_s=time.perf_counter() - t,
        cpu_s=time.process_time() - cpu,
        diagnostics=g.diagnostics(),
    )
    write_report(out / "result.json", report)
    print({k: v for k, v in report.items() if k not in ("angle8", "diagnostics")})
    print(g.rechecks)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    main(parser.parse_args().out)
