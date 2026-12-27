"""Exact common interior disks for entire closed intervals of reflection axes."""

from __future__ import annotations

import json
from fractions import Fraction

from r12_certificate import normal

S = 10**30
BALL = 566 * 10**24


def exact(path):
    raw = json.loads(path.read_bytes(), parse_float=Fraction)
    if isinstance(raw, dict):
        rows = raw["placements"]
        cx, cy = raw["center"]
    else:
        rows = [[p[k] for k in ("x", "y", "theta")] for p in raw]
        cx = cy = 0
    result = []
    for x, y, t in rows:
        nx, ny = normal(t)
        u, v = (x - cx) * S, (y - cy) * S
        assert int(u) == u and int(v) == v
        result.append((int(u), int(v), int(nx * S // 1), int(ny * S // 1)))
    assert len(result) == 15
    return result


def positive(a, b, c, p, d):
    """Prove a*t^2+b*t+c positive on [p,p+1] / 2^d."""
    m = 1 << d
    x = a * p * p + b * p * m + c * m * m
    y = a * (2 * p + 1) + b * m
    if x <= 0 or x + y <= 0:
        return False
    if a > 0 and -2 * a * (p + 1) < b * m < -2 * a * p:
        return 4 * a * c > b * b
    return True


def inside(body, q, r, chart, p, d):
    """Check one circle and half-plane, using inverse reflection of q."""
    x, y, nx, ny = body
    u, v = q
    circle = (S - r) ** 2 - x * x - y * y - u * u - v * v
    flat = -nx * x - ny * y - (r + 8) * S
    if chart == 0:
        return circle + 2 * (x * u + y * v) > 0 and flat + nx * u + ny * v > 0
    assert chart in (-1, 1)
    for bias, i, j in ((circle, 2 * x, 2 * y), (flat, nx, ny)):
        a = chart * (i * u - j * v)
        b = 2 * chart * (i * v + j * u)
        if not positive(bias - a, b, bias + a, p, d):
            return False
    return True


def witness(bodies, edge, r, chart, p, d):
    i, j, u, v = edge
    assert 0 <= i < j < 15
    return inside(bodies[j], (u, v), r, 0, p, d) and inside(bodies[i], (u, v), r, chart, p, d)
