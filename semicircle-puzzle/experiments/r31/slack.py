"""Compare the official polygon budget with geometric clearance at each grid."""

import argparse
import time
from pathlib import Path

import numpy as np
from _ledger import now_utc
from conflicts import BASE, BEST, ROOT, TARGET, contact_system, read, write_report
from semicircle_packing.config import OVERLAP_TOL
from semicircle_packing.geometry import Semicircle, semicircle_polygon

from semipack.geometry import PairTable, containment, min_enclosing_circle, pair_clearance
from semipack.io import sha256_file
from semipack.official import score_file

FILES = [BASE] + [
    ROOT / f"r30{suffix}" / "area_failure.json"
    for suffix in ("b_s3001", "b_s3003", "b_s3004", "c_s3011")
]


def inspect(path: Path) -> dict:
    p = read(path)
    grid = contact_system(p)
    shapes = [semicircle_polygon(Semicircle(*r)) for r in p]
    pairs = PairTable.upper(len(p))
    areas = np.array(
        [shapes[i].intersection(shapes[j]).area for i, j in zip(pairs.i, pairs.j, strict=True)]
    )
    clears = pair_clearance(p[:, :2], p[:, 2], pairs)
    i, j = np.nonzero(np.triu(np.ones((15, 15)), 1))
    assert np.array_equal(pairs.i, i) and np.array_equal(pairs.j, j)
    assert np.array_equal(np.column_stack([i, j])[areas > 0], grid.edges)
    assert np.allclose(grid.area, areas[areas > 0], atol=1e-14, rtol=0)
    cx, cy, r = min_enclosing_circle(p[:, :2], p[:, 2])
    slack = (r - containment(p[:, :2], p[:, 2], np.array([cx, cy]))) * 1e6
    official = score_file(path)
    assert official.valid == bool(areas.max() <= OVERLAP_TOL)
    # Each step is evaluated in its original signed grid, with no recentering.
    steps = []
    for k in range(45):
        for sign in (-1, 1):
            q = p.copy()
            b, a = divmod(k, 3)
            q[b, a] = round(q[b, a] + sign * 1e-6, 6)
            shape = semicircle_polygon(Semicircle(*q[b]))
            peak = max(
                areas[(i != b) & (j != b)].max(),
                max(shape.intersection(s).area for m, s in enumerate(shapes) if m != b),
            )
            if peak <= OVERLAP_TOL:
                steps.append([k, sign, min_enclosing_circle(q[:, :2], q[:, 2])[2]])
    return {
        "source": str(path),
        "official": official.score,
        "radius": r,
        "wall_slack": slack.tolist(),
        "violations": int((areas > OVERLAP_TOL).sum()),
        "min_clearance": float(clears.min()),
        "area_pass_steps": steps,
        "active": grid.edges.tolist(),
        "areas": areas[areas > 0].tolist(),
        "normal_slack": grid.b[:30].tolist(),
        "position_slack": clears[areas > 0].tolist(),
        "contacts": int((areas > 0).sum()),
    }


def main(out: Path):
    out.mkdir()
    write_report(
        out / "manifest.json",
        {
            "created_utc": now_utc(),
            "seed": "deterministic",
            "target": TARGET,
            "incumbent": BEST,
            "budget_cpu_s": 90,
            "threads": 1,
            "hypothesis": "Measure heterogeneity of area slack and one-step repairs",
            "inputs": {str(f): sha256_file(f) for f in [*FILES, Path("experiments/r31/slack.py")]},
        },
    )
    t, cpu = time.perf_counter(), time.process_time()
    cases = [inspect(f) for f in FILES]
    write_report(
        out / "result.json",
        {"cases": cases, "cpu_s": time.process_time() - cpu, "wall_s": time.perf_counter() - t},
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    main(parser.parse_args().out)
