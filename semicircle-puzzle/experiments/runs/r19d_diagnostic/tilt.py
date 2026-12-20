"""Two isolated pairs, with tangential offsets fixed at the continuous reference."""

import time
from math import cos, pi, remainder, sin

from r13c_stress import constraints, make_model, np, shapely, stresses
from scipy.optimize import brentq


def pair(i, j, p):
    # Use the tangent and normal frame of body i.
    x, y, t = p[i]
    n = np.array([cos(t), sin(t)])
    d = p[j, :2] - [x, y]
    u, v = n @ d, np.array([-n[1], n[0]]) @ d
    return 1e6 * u, v, 1e6 * remainder(p[j, 2] - t - pi, 2 * pi)


def scan(k, m, a, w):
    i, j = m.edges[k]
    u0, v, phi = pair(i, j, m.state.placements)
    t = np.linspace(-pi / 2, pi / 2, 4096)
    ref = shapely.Polygon(np.column_stack([np.cos(t), np.sin(t)]))

    def maximum(turn):
        def error(u):
            arc = np.column_stack([u * 1e-6 - np.cos(alpha), v - np.sin(alpha)])
            return shapely.intersection(ref, shapely.Polygon(arc)).area - 1e-6

        alpha = t + turn * 1e-6
        return brentq(error, u0 - 20, u0 + 20, xtol=1e-11)

    initial = maximum(phi)
    print("contact", i, j, "offset", u0, "tangential", v, "tilt", phi, "limit", initial)
    print("branch offset   tilt   displacement    linear   excess  weighted")
    for sign in [-1, 1]:
        raw = sign * pi * 1e6 + phi
        for dt in range(-3, 4):
            tilt = phi + round(raw) - raw + dt
            limit = maximum(tilt) - initial
            linear = -(tilt - phi) * a[k, 3 * j + 2]
            excess = linear - limit
            print(
                sign,
                dt,
                *[round(float(x), 8) for x in (tilt, limit, linear, excess, w[k] * excess)],
            )


def main():
    start = time.process_time()
    m = make_model()
    a, _ = constraints(m, np.zeros(45))
    w = stresses(a)
    for k in [0, 21]:
        scan(k, m, a, w)
    print("CPU", time.process_time() - start)


if __name__ == "__main__":
    main()
