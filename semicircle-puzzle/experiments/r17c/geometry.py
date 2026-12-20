"""Exact overlap witnesses in the idealized 4096-vertex model."""

from __future__ import annotations

from fractions import Fraction as Q
from functools import cache
from math import atan2, gcd, pi

from r12_certificate import normal as taylor

U = 10**6
S = 10**26
PI = Q("3.141592653589793238462643383279502884197")
Point = tuple[int, int]
Pose = tuple[int, int, int]


@cache
def trig(t: Q) -> Point:
    c, s = taylor(t)
    return int(c * S), int(s * S)


@cache
def chain(t: int) -> list[Point]:
    """Inward perturbed arc vertices in S units. See README for roundoff proof."""
    c, s = trig(Q(t, U))
    a, b = trig(PI / 4095)
    x, y = s, -c
    out = []
    for _ in range(4096):
        out.append((x + (c - 2 * x) // (2 * 10**16), y + (s - 2 * y) // (2 * 10**16)))
        x, y = (a * x - b * y) // S, (b * x + a * y) // S
    return out


def patch(p: Pose, delta: int, marks: list[tuple[float, float]], dx: int, dy: int) -> list[Point]:
    """Pick an inner polygon. Approximate marks affect power only."""
    x, y, t = p
    points = chain(t + delta)
    idx = {0, 2048, 4095}
    for a, b in marks:
        angle = atan2(b - y / U, a - x / U) - t / U
        z = round((((angle + pi) % (2 * pi)) - pi + pi / 2) * 4095 / pi)
        idx.update(range(max(z - 40, 0), min(z + 41, 4096)))
    return [(points[i][0] + dx, points[i][1] + dy) for i in sorted(idx)]


def area(a: list[Point], b: list[Point]) -> int:
    """Lower bound on twice the intersection area in S-squared units."""
    if len(a) < 3 or len(b) < 3:
        raise ValueError("Incomplete polygon")
    pts = [(x, y, 1) for x, y in a]
    for i, (x, y) in enumerate(b):
        u, v = b[i - 1]
        r, s = v - y, x - u
        t = -u * r - v * s
        if not pts:
            return 0
        ds = [r * h + s * k + t * w for h, k, w in pts]
        if min(ds) >= 0:
            continue
        new = []
        for j, d in enumerate(ds):
            e = ds[j - 1]
            if (d < 0 < e) or (e < 0 < d):
                h, k, w = pts[j]
                h0, k0, w0 = pts[j - 1]
                xx = abs(d) * h0 + abs(e) * h
                yy = abs(d) * k0 + abs(e) * k
                zz = abs(d) * w0 + abs(e) * w
                g = gcd(xx, yy, zz)
                new.append((xx // g, yy // g, zz // g))
            if d >= 0:
                new.append(pts[j])
        pts = new
    return sum(
        (pts[i - 1][0] * y - pts[i - 1][1] * x) // (z * pts[i - 1][2])
        for i, (x, y, z) in enumerate(pts)
    )


def check_pair(
    p: Pose, q: Pose, k: int, coeff: list[int], rhs: int, marks: list, scale: int
) -> int:
    """All translations violating the proposed linear cut must overlap."""
    a, b, c, e = coeff
    d = a * a + b * b
    if not 0 < d <= (scale * 101 // 100) ** 2:
        raise ValueError("Bad projection")
    x, y = p[0] - q[0], p[1] - q[1]
    if x * x + y * y > 4 * U * U:
        raise ValueError("Center distance too large")
    # Undo the rotation of q. First order rotation contributes (a*y-b*x)*t_q/U.
    residual = abs((a * y - b * x) - (c + e) * U)
    error = (residual * k + 5 * k * k * scale + U - 1) // U
    limit = 6 * k * scale
    second = patch(q, 0, marks, 0, 0)
    least = 10 * S * S
    for diff in range(-2 * k, 2 * k + 1):
        low = rhs - c * diff - error
        if low > limit:
            continue
        # Enlarge the corners, then round to the S-lattice. Projection error < 1.
        for normal in (low - 1, limit + 1):
            for tangent in (-(limit + 1), limit + 1):
                dx = x * S // U + (a * normal - b * tangent) * S // (U * d)
                dy = y * S // U + (b * normal + a * tangent) * S // (U * d)
                first = patch(p, diff, marks, dx, dy)
                value = area(first, second)
                least = min(least, value)
                if value <= 2 * S * S // U:
                    raise ValueError(
                        f"Failed corner {diff} {normal} {tangent} {value / (2 * S * S)}"
                    )
    return least
