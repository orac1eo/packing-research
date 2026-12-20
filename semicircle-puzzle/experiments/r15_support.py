"""Certify the enclosing radius of the overlapping round 15 placement."""

from __future__ import annotations

import json
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path

from r12_certificate import SCALE, TERMS, Vec, normal, support

FILE = Path("solutions/round15_official.json")
SHA = "3faebd23c6622d197451d67bc3d89936f50b5b1c1283bd00702fc69b5aed6399"
ACTIVE = (2, 5, 11)
LOW = Q("2.94852693159913")
HIGH = Q("2.94852693159914")
ANGLE = Q("0.36")


def diff(a: Vec, b: Vec) -> Vec:
    return a[0] - b[0], a[1] - b[1]


def squared(a: Vec) -> Q:
    return a[0] ** 2 + a[1] ** 2


def solve(a: Vec, b: Vec, u: Q, v: Q) -> Vec:
    det = a[0] * b[1] - a[1] * b[0]
    if not det:
        raise ValueError("Collinear centers")
    return (u * b[1] - v * a[1]) / det, (a[0] * v - b[0] * u) / det


def certify(rows: list[dict[str, Q]]) -> tuple[Vec, tuple[Q, Q, Q], Q]:
    if len(rows) != 15:
        raise ValueError("Unexpected body count")
    pts = [(p["x"], p["y"]) for p in rows]
    a, b, c = (pts[i] for i in ACTIVE)
    u, v = diff(b, a), diff(c, a)
    o = solve(u, v, (squared(b) - squared(a)) / 2, (squared(c) - squared(a)) / 2)
    offset = diff(o, a)
    s, t = solve((u[0], v[0]), (u[1], v[1]), *offset)
    weights = (1 - s - t, s, t)
    if min(weights) <= 0:
        raise ValueError("Circumcenter outside support triangle")
    rho2 = squared(offset)
    if not (LOW - 1) ** 2 < rho2 < (HIGH - 1) ** 2:
        raise ValueError("Radius interval failed")
    for i, point in enumerate(pts):
        w = diff(point, o)
        if i in ACTIVE:
            nx, ny = normal(rows[i]["theta"])
            err = (abs(w[0]) + abs(w[1])) * Q(TERMS // 2 + 2, SCALE)
            margin = w[0] * nx + w[1] * ny - err
            if squared(w) != rho2 or margin <= ANGLE * (HIGH - 1):
                raise ValueError("Radial direction lacks angular margin")
        # When a full disk would protrude, check the actual half disk.
        elif squared(w) > rho2 and (
            squared(w) + 1 + 2 * support(w, normal(rows[i]["theta"])) > LOW**2
        ):
            raise ValueError("Containment failure")
    return o, weights, rho2


if __name__ == "__main__":
    raw = FILE.read_bytes()
    if sha256(raw).hexdigest() != SHA:
        raise ValueError("Unexpected competition file")
    center, weights, rho2 = certify(json.loads(raw, parse_float=Q, parse_int=Q))
    print(
        json.dumps(
            {
                "active": ACTIVE,
                "center": list(map(str, center)),
                "barycentric": list(map(str, weights)),
                "rho_squared": str(rho2),
                "radius_open_interval": [str(LOW), str(HIGH)],
                "angle_margin_radians": str(ANGLE),
            },
            indent=2,
        )
    )
