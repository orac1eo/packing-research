"""Check strict separation and containment of the printed decimal witnesses.

Verification needs only the standard library. Use --generate with the research
environment to propose integer axes from the numerical contact normals.
"""

from __future__ import annotations

import argparse
import json
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from math import isqrt
from pathlib import Path

RUN = Path("experiments/runs/r12b2_strict")
CASES = {
    "continuous": ("2.948680783872", ["0", "0"]),
    "strict": ("2.948681331177", ["-3.855243197061438e-7", "-6.860270167936265e-8"]),
}
SCALE = 10**40
TERMS = 320
Vec = tuple[Q, Q]


def normal(angle: Q) -> Vec:
    """Lower endpoints for cos and sin, each within (TERMS/2 + 2)/SCALE."""
    term = Q(1)
    sums = [0, 0]
    for k in range(TERMS):
        signed = term if k % 4 < 2 else -term
        sums[k % 2] += signed.numerator * SCALE // signed.denominator
        term = term * angle / (k + 1)
    # Taylor's theorem applies to the degree 319 polynomials for both functions.
    if abs(term) * SCALE >= 1:
        raise ValueError("Angle exceeds the verified Taylor range")
    return Q(sums[0] - 1, SCALE), Q(sums[1] - 1, SCALE)


def norm_upper(v: Vec) -> Q:
    q = v[0] ** 2 + v[1] ** 2
    return Q(isqrt(q.numerator * SCALE**2 // q.denominator) + 1, SCALE)


def support(u: Vec, n: Vec) -> Q:
    """Outward bound for a centered half disk using a lower-endpoint normal."""
    x, y = u
    c, s = n
    error = (abs(x) + abs(y)) * Q(TERMS // 2 + 2, SCALE)
    if x * c + y * s + error < 0:
        return abs(y * c - x * s) + error
    return norm_upper(u)


def verify(raw: bytes, proof: dict) -> int:
    """Return the minimum guaranteed gap in units of 1e-15."""
    if sha256(raw).hexdigest() != proof["sha256"]:
        raise ValueError("Unexpected witness digest")
    rows = json.loads(raw, parse_float=Q, parse_int=Q)
    if len(rows) != 15:
        raise ValueError("Expected fifteen poses")
    normals = [normal(p["theta"]) for p in rows]
    cx, cy = map(Q, proof["center"])
    radius = Q(proof["radius"])
    if radius <= 0:
        raise ValueError("Nonpositive radius")
    for p, n in zip(rows, normals, strict=True):
        x, y = p["x"] - cx, p["y"] - cy
        if x * x + y * y + 1 + 2 * support((x, y), n) > radius**2:
            raise ValueError("Containment failed")
    gaps = []
    pairs = combinations(range(15), 2)
    for (i, j), axis in zip(pairs, proof["axes"], strict=True):
        x, y = map(Q, axis)
        gap = (rows[j]["x"] - rows[i]["x"]) * x + (rows[j]["y"] - rows[i]["y"]) * y
        gap -= support((x, y), normals[i]) + support((-x, -y), normals[j])
        if gap <= 0:
            raise ValueError(f"Separation failed for pair {i}, {j}")
        gaps.append((gap * 10**15) // norm_upper((x, y)))
    return min(gaps)


def propose(raw: bytes, radius: str, center: list[str]) -> dict:
    import numpy as np

    from semipack.geometry import PairTable, pair_clearance

    rows = np.asarray([[p["x"], p["y"], p["theta"]] for p in json.loads(raw)])
    g = pair_clearance(rows[:, :2], rows[:, 2], PairTable.upper(15), grad=True)
    axes = np.rint(np.column_stack((g.ux, g.uy)) * 1e15).astype(np.int64)
    return {
        "sha256": sha256(raw).hexdigest(),
        "radius": radius,
        "center": center,
        "axes": axes.tolist(),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    args = parser.parse_args()
    for case, (radius, center) in CASES.items():
        raw = Path(f"solutions/round12_{case}.json").read_bytes()
        path = RUN / f"certificate_{case}.json"
        proof = propose(raw, radius, center) if args.generate else json.loads(path.read_bytes())
        if proof["radius"] != radius:
            raise ValueError("Unexpected radius")
        gap = verify(raw, proof)
        if args.generate:
            proof["gap_units_1e-15"] = gap
            path.write_text(json.dumps(proof, indent=2) + "\n")
        if gap != proof["gap_units_1e-15"]:
            raise ValueError("Inconsistent gap bound")
        print(f"{case} verified 105 pairs, gap >= {gap}e-15, radius <= {radius}")


if __name__ == "__main__":
    main()
