"""Certify the two fixed-center obstructions by inner polygon area."""

import json
import sys
import time
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

from _ledger import now_utc
from geometry import S, U, area, patch
from semicircle_packing.geometry import Semicircle, semicircle_polygon

RUNS = Path("experiments/runs")
SOURCE = RUNS / "r42a_recover"
OUT = RUNS / "r42a_certify"
LIMIT = 2 * S * S // U
CASES = [SOURCE / "trial_000.json", SOURCE / "trial_054.json"]
WIDTH = 20


def minimum_by_shared(grid, i, j, width):
    """For each angle of j, take the smallest certified lower bound over i."""
    p, q = grid[i], grid[j]
    poly = [semicircle_polygon(Semicircle(*(v / U for v in x))) for x in (p, q)]
    points = list(poly[0].intersection(poly[1]).exterior.coords)
    marks = [min(points), max(points)]
    dx, dy = ((a - b) * (S // U) for a, b in zip(p[:2], q[:2], strict=True))
    angles = range(-width, width + 1)
    left = [patch(p, t, marks, dx, dy) for t in angles]
    right = [patch(q, t, marks, 0, 0) for t in angles]
    return [min(area(x, y) for x in left) for y in right]


def poses(path):
    rows = json.loads(path.read_bytes(), parse_float=Fraction)
    grid = [tuple(row[k] * U for k in ("x", "y", "theta")) for row in rows]
    assert all(v == int(v) for row in grid for v in row)
    return [tuple(map(int, row)) for row in grid]


def certify(width):
    first, second = map(poses, CASES)
    x = minimum_by_shared(first, 9, 14, width)
    y = minimum_by_shared(second, 6, 11, width)
    z = minimum_by_shared(second, 14, 11, width)
    gap1 = min(x) - LIMIT
    gap2 = min(map(max, y, z)) - LIMIT
    assert gap1 > 0 and gap2 > 0
    return {
        "width": width,
        "pair_9_14": x,
        "pair_6_11": y,
        "pair_14_11": z,
        "limit": LIMIT,
        "min_excess": [gap1, gap2],
    }


def main():
    if not __debug__:
        raise ValueError("Assertions required")
    check = "--check" in sys.argv
    if not check:
        OUT.mkdir()
        manifest = {
            "method": "Exact inward polygon intersection",
            "hypothesis": "The angular conflicts survive exact area tests on wider domains.",
            "started": now_utc(),
            "width": WIDTH,
            "budget_cpu_s": 43,
            "inputs": {
                str(p): sha256(p.read_bytes()).hexdigest()
                for p in [
                    *CASES,
                    Path("experiments/r42/certify42.py"),
                    Path("experiments/r17c/geometry.py"),
                    Path("experiments/r12_certificate.py"),
                ]
            },
        }
        (OUT / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    start, cpu = time.perf_counter(), time.process_time()
    cert = certify(WIDTH)
    result = {
        "certificate": cert,
        "cpu_s": time.process_time() - cpu,
        "wall_s": time.perf_counter() - start,
    }
    path = OUT / "result.json"
    if check:
        assert cert == json.loads(path.read_bytes())["certificate"]
    else:
        path.write_text(json.dumps(result, indent=2) + "\n")
    print(WIDTH, cert["min_excess"], result["cpu_s"])


if __name__ == "__main__":
    main()
