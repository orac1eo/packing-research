"""Quantify the contact and containment tradeoff on the paired control."""

import argparse
import json
import time
from pathlib import Path

from geometric import Geometric, check_angles, np
from nearby import BEST, TARGET
from projection import POOL, now_utc, sha256_file, write_report
from run_slices import ROOT
from slices import Slices

from semipack.geometry import min_enclosing_circle


def main(out):
    source = ROOT / "r24d_control/manifest.json"
    sample = json.loads(source.read_bytes())["sample"]
    out.mkdir()
    write_report(
        out / "manifest.json",
        {
            "created_utc": now_utc(),
            "seed": "deterministic",
            "budget_cpu_s": 120,
            "shared": "D",
            "threads": 1,
            "sample": str(source),
            "target": TARGET,
            "sources": {
                str(p): sha256_file(p)
                for p in (
                    source,
                    POOL,
                    Path("experiments/r24/frontier.py"),
                    Path("experiments/r24/geometric.py"),
                )
            },
        },
    )
    start, cpu = time.perf_counter(), time.process_time()
    g = Geometric(455, 0.0072, 880, 0, 0)
    pool = np.load(POOL)
    target = (BEST - g.model.state.radius) * 1e6 + 0.0004
    records = []
    for j in sample:
        if time.process_time() - cpu > 95:
            break
        for branch, n, raw, trials in Slices.candidates(g, pool[j], target, 0.076, 130000, 3):
            for i, p in enumerate(trials):
                _, areas, _ = check_angles(p, g.model.pairs)
                r = min_enclosing_circle(p[:, :2], p[:, 2])[2]
                records.append(
                    [
                        j,
                        branch,
                        i,
                        bool(g.predicted[i]),
                        float(r),
                        float(areas.max()),
                        int(areas.argmax()),
                    ]
                )
    outside = [v for v in records if v[0] != 37611 and v[5] <= 1e-6]
    small = [v for v in records if v[4] < TARGET]
    report = {
        "tested": len(records),
        "subleader_geometry": len(small),
        "outside_pass": len(outside),
        "best_outside": min(outside, key=lambda v: v[4], default=None),
        "lowest_area": min(small, key=lambda v: v[5], default=None),
        "wall_s": time.perf_counter() - start,
        "cpu_s": time.process_time() - cpu,
    }
    write_report(out / "result.json", report)
    write_report(out / "leaves.json", records)
    print(report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    main(parser.parse_args().out)
