"""Verify the fractional orbit obstruction with integer arithmetic only."""

from bisect import bisect_left
from functools import cache
from itertools import pairwise
from math import factorial, isqrt
from pathlib import Path

POSE = 10**8
ANGLE = 10**5
PI_LO = 314159
PI_HI = 314160
COS = 10**14


def require(condition):
    if not condition:
        raise ValueError("Invalid certificate")


@cache
def coefficients(degree: int) -> list[int]:
    out = []
    for j in range(degree, -1, -2):
        coefficient = factorial(degree) // factorial(j) * ANGLE ** (degree - j)
        out.append(-coefficient if j % 4 >= 2 else coefficient)
    return out


def polynomial(degree: int, k: int) -> int:
    """Taylor numerator at k/ANGLE with denominator n! ANGLE^n."""
    result = 0
    for coefficient in coefficients(degree):
        result = result * k * k + coefficient
    return result * (k if degree % 2 else 1)


@cache
def minus_cosines() -> list[int]:
    # sin polynomial of degree 19 is a lower bound, 21 an upper bound.
    require(polynomial(19, PI_LO) > 0 > polynomial(21, PI_HI))
    denominator = factorial(20) * ANGLE**20
    bounds = [(-polynomial(20, k) * COS) // denominator for k in range(PI_LO + 1)]
    require(all(x <= y for x, y in pairwise(bounds)))
    return bounds


def acos_upper(num: int, den: int) -> int:
    """Upward bound for acos(clamp(num/den)) in units of 1/ANGLE."""
    require(den > 0)
    if num >= den:
        return 0
    if num <= -den:
        return PI_HI
    return bisect_left(minus_cosines(), -(num * COS // den))


def orbit_limits(d: int, c: int, s: int, t: int) -> tuple[int, int]:
    """Upper bounds for disk and half-plane angular half widths on [s,t]."""
    q = d * d - POSE * POSE
    if s * s <= q <= t * t:
        beta = acos_upper(isqrt(q), d)
    else:
        r = t if q > t * t else s
        beta = acos_upper(r * r + q, 2 * d * r) if r else PI_HI
    r = t if c > 0 else s
    gamma = acos_upper(d * c, r * POSE) if r else PI_HI
    return beta, gamma


def verify(path: Path, radius: int, step: int) -> tuple[int, int]:
    raw = [[int(x) for x in line.split()] for line in path.read_text().splitlines()]
    require(sum(w for d, c, w in raw) == 15 * POSE)
    require(sum(w for d, c, w in raw if c <= 0 and d <= POSE) <= POSE)
    require(radius % step == 0 and step > 0 and radius > 0)
    orbits = []
    for d, c, w in raw:
        require(0 < d <= radius - POSE and 0 < abs(c) <= POSE and w > 0)
        alpha_hi = acos_upper(c, POSE)
        alpha_lo = PI_LO - acos_upper(-c, POSE)
        orbits.append((d, c, w, alpha_lo, alpha_hi))
    worst = (0, 0)
    for start in range(0, radius, step):
        total = 0
        possible = 0
        for d, c, w, lo, hi in orbits:
            b, g = orbit_limits(d, c, start, start + step)
            direct = max(0, min(2 * b, 2 * g, b + g - lo))
            wrapped = max(0, b + g + hi - 2 * PI_LO)
            if direct + wrapped:
                possible += w
            total += (direct + wrapped) * w
        if possible <= POSE:
            continue  # A single disk of weight at most one always fits.
        worst = max(worst, (total, start))
    require(worst[0] < 2 * PI_LO * POSE)
    return worst


def pair_cut(path: Path):
    rows = [[int(x) for x in line.split()] for line in path.read_text().splitlines()]
    require(all(w % POSE == 0 for _, _, w in rows))
    d = 186500000
    selected = [(c, w // POSE) for offset, c, w in rows if offset == d]
    radius1, radius2 = 188200000, 231300000
    delta = 10650
    total = 0
    for c, n in selected:
        require(0 < c < POSE)
        broad, narrow = [], []
        for radius in [radius1, radius2]:
            require(d < radius < d + POSE)
            cos_num = radius**2 + d**2 - POSE**2
            cos_den = 2 * d * radius
            b = PI_LO - acos_upper(-cos_num, cos_den)
            g = PI_LO - acos_upper(-d * c, radius * POSE)
            a = acos_upper(c, POSE)
            require(b <= PI_LO - acos_upper(-c, POSE))
            broad.append(b)
            narrow.append(min(b, g - a))
        require(broad[0] - broad[1] <= delta)
        require(0 < narrow[0] <= narrow[1])
        total += n * (broad[0] + max(narrow[0], narrow[1] - delta))
    require(total > 2 * PI_HI)
    return total


if __name__ == "__main__":
    print("Fractional", verify(Path(__file__).with_name("orbits.txt"), 283700000, 100000))
    print("Integral", verify(Path(__file__).with_name("integral.txt"), 286500000, 10000))
    print("Pair cut", pair_cut(Path(__file__).with_name("integral.txt")))
