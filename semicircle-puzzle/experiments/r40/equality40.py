"""Certify equality of the two true radii with rational arithmetic."""

import hashlib
import json
import time
from datetime import UTC, datetime
from fractions import Fraction as F
from math import factorial, isqrt
from pathlib import Path

FILES = [Path(f"solutions/round{k}_official.json") for k in (15, 40)]
SUPPORT = (2, 5, 11)
PLACES = 20
Point = tuple[F, F]


def sub(a: Point, b: Point) -> Point:
    return a[0] - b[0], a[1] - b[1]


def dot(a: Point, b: Point) -> F:
    return a[0] * b[0] + a[1] * b[1]


def cross(a: Point, b: Point) -> F:
    return a[0] * b[1] - a[1] * b[0]


def circumcenter(a: Point, b: Point, c: Point) -> Point:
    u, v = sub(b, a), sub(c, a)
    d = 2 * cross(u, v)
    return (
        a[0] + (dot(u, u) * v[1] - dot(v, v) * u[1]) / d,
        a[1] + (dot(v, v) * u[0] - dot(u, u) * v[0]) / d,
    )


def facing(p: Point, t: F) -> tuple[F, F, F]:
    """Dot and cross with the unit normal, with a common Taylor remainder."""
    c = sum((-1) ** k * t ** (2 * k) / factorial(2 * k) for k in range(14))
    s = sum((-1) ** k * t ** (2 * k + 1) / factorial(2 * k + 1) for k in range(14))
    error = (abs(p[0]) + abs(p[1])) * abs(t) ** 28 / factorial(28)
    return dot(p, (c, s)), cross(p, (c, s)), error


def certify(path: Path) -> dict:
    data = json.loads(path.read_text(), parse_float=F, parse_int=F)
    assert len(data) == 15
    points = [(r["x"], r["y"]) for r in data]
    center = circumcenter(*(points[i] for i in SUPPORT))
    rel = [sub(p, center) for p in points]
    u, v, w = (rel[i] for i in SUPPORT)
    # Positive barycentric coordinates put the center inside the triangle.
    weights = [cross(v, w), cross(w, u), cross(u, v)]
    assert min(weights) > 0 or max(weights) < 0
    rho2 = dot(u, u)
    assert rho2 == dot(v, v) == dot(w, w) > 0
    scale = 10**PLACES
    lo = isqrt(rho2.numerator * scale**2 // rho2.denominator)
    for i, p in enumerate(rel):
        if i in SUPPORT:
            d, _, e = facing(p, data[i]["theta"])
            assert d > e
        elif i == 1:
            d, h, e = facing(p, data[i]["theta"])
            assert d + e < 0
            assert dot(p, p) + 1 + 2 * (abs(h) + e) < (1 + F(lo, scale)) ** 2
        else:
            assert dot(p, p) < rho2
    return {
        "file": str(path),
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "center": [str(z) for z in center],
        "rho_squared": str(rho2),
        "radius_interval": [f"1+{lo + j}/{scale}" for j in (0, 1)],
    }


def main():
    if not __debug__:
        raise RuntimeError("Run the certificate with assertions enabled")
    out = Path("experiments/runs/r40d_equality")
    out.mkdir()
    start, cpu = time.perf_counter(), time.process_time()
    files = [*FILES, Path("experiments/r40/equality40.py")]
    manifest = {
        "method": "Rational active triangle and endpoint enclosure",
        "hypothesis": "Both printed grids have exactly equal true enclosing radius.",
        "started": datetime.now(UTC).isoformat(),
        "budget_cpu_s": 10,
        "inputs": {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in files},
    }
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    records = [certify(p) for p in FILES]
    assert records[0]["rho_squared"] == records[1]["rho_squared"]
    result = {
        "records": records,
        "cpu_s": time.process_time() - cpu,
        "wall_s": time.perf_counter() - start,
    }
    (out / "result.json").write_text(json.dumps(result, indent=2) + "\n")
    print(result)


if __name__ == "__main__":
    main()
