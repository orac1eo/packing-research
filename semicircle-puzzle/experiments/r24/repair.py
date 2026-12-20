"""Check one-step compatibility around below-target but overlapping leaves."""

import argparse
import json
import time
from fractions import Fraction
from pathlib import Path

from geometric import Geometric, np
from nearby import BEST, TARGET
from projection import POOL, now_utc, sha256_file, write_report
from r16_box import DELTAS, projections, solve
from run_slices import ROOT
from slices import Slices

from semipack.caps import ContactPatches
from semipack.io import round_placements, serialize
from semipack.official import score_file


def masks(p, pairs):
    patches = ContactPatches(p, pairs, 1.5e-5)
    areas = np.empty((27, 27, pairs.count))
    # Pair endpoints cannot all share a two-coloring. Evaluate each pair
    # by selecting its left and right transformed polygon independently.
    import shapely

    from semipack.caps import _rotate

    shapes = []
    grid = np.rint(p * 1e6)
    for d in DELTAS:
        q = (grid + d) / 1e6
        coords = _rotate(patches.points, q[patches.ids, 2]) + q[patches.ids, :2]
        shapes.append(shapely.polygons(shapely.linearrings(coords, indices=patches.groups)))
    shapes = np.array(shapes)
    areas[:] = shapely.area(
        shapely.intersection(shapes[:, None, : pairs.count], shapes[None, :, pairs.count :])
    )
    valid = (areas <= 1e-6 + 1e-14).transpose(2, 0, 1)
    table = valid @ (1 << np.arange(27))
    return [
        (int(i), int(j), row.tolist()) for i, j, row in zip(pairs.i, pairs.j, table, strict=True)
    ]


def main(out):
    out.mkdir()
    source = ROOT / "r24d_frontier/leaves.json"
    cases = [row[:3] for row in json.loads(source.read_bytes()) if row[4] < TARGET]
    paths = [source, POOL, Path("experiments/r24/repair.py"), Path("experiments/r16_box.py")]
    write_report(
        out / "manifest.json",
        {
            "seed": "deterministic",
            "created_utc": now_utc(),
            "threads": 1,
            "budget_cpu_s": 75,
            "shared": "D",
            "cases": cases,
            "sources": {str(p): sha256_file(p) for p in paths},
        },
    )
    start, cpu = time.perf_counter(), time.process_time()
    g = Geometric(455, 0.0072, 880, 0, 0)
    pool = np.load(POOL)
    rows = []
    for j in sorted({r[0] for r in cases}):
        g.last = None
        for branch, n, raw, trials in Slices.candidates(
            g, pool[j], (BEST - g.model.state.radius) * 1e6 + 0.0004, 0.076, 130000, 3
        ):
            for i, p in enumerate(trials):
                if [j, branch, i] not in cases or time.process_time() - cpu > 70:
                    continue
                points = (np.rint(p * 1e6).astype(int)[:, None, :] + np.array(DELTAS)).tolist()
                normals, lower = projections(points)
                result = solve(masks(p, g.model.pairs), normals, lower, Fraction(str(TARGET)))
                record = {"index": [j, branch, i], **result}
                if result["witness"] is not None:
                    q = (
                        np.array([r[k] for r, k in zip(points, result["witness"], strict=True)])
                        / 1e6
                    )
                    path = out / f"trial_{j}_{branch}_{i}.json"
                    path.write_text(
                        serialize(
                            round_placements(
                                [dict(zip(("x", "y", "theta"), pt, strict=True)) for pt in q]
                            )
                        )
                    )
                    verdict = score_file(path)
                    record.update(valid=verdict.valid, score=verdict.score)
                rows.append(record)
                print(record, flush=True)
    write_report(
        out / "result.json",
        {
            "results": rows,
            "wall_s": time.perf_counter() - start,
            "cpu_s": time.process_time() - cpu,
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    main(parser.parse_args().out)
