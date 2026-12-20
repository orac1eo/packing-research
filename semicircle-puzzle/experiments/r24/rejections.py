"""Serialize and score all below-target geometries from the control replay."""

import argparse
import json
import time
from pathlib import Path

from geometric import Geometric, np
from nearby import BEST, TARGET
from projection import POOL, now_utc, score_file, sha256_file, write_report
from run_slices import ROOT
from slices import Slices

from semipack.geometry import min_enclosing_circle
from semipack.io import round_placements, serialize


def main(out):
    out.mkdir()
    source = ROOT / "r24d_frontier/leaves.json"
    leaves = json.loads(source.read_bytes())
    cases = [r for r in leaves if r[4] < TARGET]
    sources = [source, POOL, Path("experiments/r24/rejections.py")]
    write_report(
        out / "manifest.json",
        {
            "seed": "deterministic",
            "created_utc": now_utc(),
            "threads": 1,
            "budget_cpu_s": 120,
            "shared": "D",
            "sources": {str(p): sha256_file(p) for p in sources},
        },
    )
    start, cpu = time.perf_counter(), time.process_time()
    g = Geometric(455, 0.0072, 880, 0, 0)
    pool = np.load(POOL)
    records = []
    for j in sorted({v[0] for v in cases}):
        g.last = None
        batches = list(
            Slices.candidates(
                g, pool[j], (BEST - g.model.state.radius) * 1e6 + 0.0004, 0.076, 130000, 3
            )
        )
        for idx, branch, i, _, radius, *_ in cases:
            if j != idx:
                continue
            q = batches[branch][3][i]
            assert abs(min_enclosing_circle(q[:, :2], q[:, 2])[2] - radius) < 1e-12
            path = out / f"rejected_{j}_{branch}_{i}.json"
            path.write_text(
                serialize(
                    round_placements([dict(zip(("x", "y", "theta"), p, strict=True)) for p in q])
                )
            )
            result = score_file(path)
            assert not result.valid
            records.append(
                {
                    "file": path.name,
                    "sha256": sha256_file(path),
                    "valid": result.valid,
                    "errors": result.errors,
                    "geometric_radius": radius,
                }
            )
    write_report(
        out / "result.json",
        {
            "rows": records,
            "wall_s": time.perf_counter() - start,
            "cpu_s": time.process_time() - cpu,
        },
    )
    print(len(records), "invalid grids")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    main(parser.parse_args().out)
