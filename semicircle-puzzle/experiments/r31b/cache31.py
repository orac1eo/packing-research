"""Certify individual violations surviving the 3003 relaxation."""

import json
import time
from functools import lru_cache
from pathlib import Path

from geometry import patch
from repair31 import (
    FREE,
    INPUTS,
    LIMIT,
    RUNS,
    SCORER_COMMIT,
    S,
    Semicircle,
    U,
    area,
    digest,
    now_utc,
    poses,
    save,
    search,
    semicircle_polygon,
)


def run(out):
    start, cpu = time.monotonic(), time.process_time()
    out.mkdir()
    path = RUNS / "r31b_tight/r30b_s3003_32.json"
    save(
        out / "manifest.json",
        {
            "created_utc": now_utc(),
            "seed": 3003,
            "threads": 1,
            "budget_cpu_s": 140,
            "wall_stop_s": 110,
            "scorer_commit": SCORER_COMMIT,
            "width": 32,
            "hypothesis": "With cached pair exclusions, all residual leaves of the four-body relaxation fail a direct polygon check",
            "inputs": {
                str(p): digest(p)
                for p in [
                    path,
                    INPUTS[2],
                    Path(__file__),
                    Path(__file__).with_name("repair31.py"),
                    Path("experiments/r17c/geometry.py"),
                ]
            },
        },
    )
    proof = json.loads(path.read_text())
    grid = poses(INPUTS[2])
    certificates = []

    count = 0
    cache = {}

    @lru_cache(maxsize=1024)
    def shape(p):
        return semicircle_polygon(Semicircle(*(v / U for v in p)))

    def reject(witness):
        nonlocal count
        count += 1
        if time.monotonic() - start > 110:
            return False
        moved = grid.copy()
        for i, delta in zip(FREE, witness, strict=True):
            moved[i] = tuple(a + b for a, b in zip(grid[i], delta, strict=True))

        for i, j, *_ in proof["contacts"]:
            key = (i, j, moved[i], moved[j])
            if cache.get(key):
                return True
            if key in cache:
                continue
            cache[key] = False
            lens = shape(moved[i]).intersection(shape(moved[j]))
            if lens.area < 1e-6:
                continue
            pts = list(lens.exterior.coords)
            marks = [min(pts), max(pts)]
            value = area(
                *(
                    patch(moved[t], 0, marks, moved[t][0] * S // U, moved[t][1] * S // U)
                    for t in (i, j)
                )
            )
            if value > LIMIT:
                cache[key] = True
                certificates.append([witness, i, j, marks, value])
                return True
        return False

    result = search(proof, 32, FREE, reject)
    save(out / "certificates.json", certificates)
    save(
        out / "result.json",
        {
            "test": result,
            "unique_exclusions": len(certificates),
            "leaves": count,
            "unique_checks": len(cache),
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.monotonic() - start,
        },
    )


if __name__ == "__main__":
    import sys

    run(Path(sys.argv[1]))
