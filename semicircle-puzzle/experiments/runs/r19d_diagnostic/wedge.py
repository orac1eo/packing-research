"""Test the flat-wedge integral at isolated pair thresholds."""

import time
from math import sqrt

from cross import LIMITS
from r14a import mode_basis, restore
from tilt import make_model, np, pair, pi, shapely


def threshold(phi: float, v: float) -> float:
    """Return the flat-strip threshold in microunits when -1 < v < 0."""
    width = 2 + v
    if abs(phi) * width * width <= 2:
        return 1 / width - phi * v / 2
    return sqrt(2 * abs(phi)) + (-phi * (1 + v) if phi > 0 else phi)


def main():
    start = time.process_time()
    m, _ = restore(make_model(), mode_basis(), np.array([450, 110, 0, 0]) * 1e-6)
    t = np.linspace(-pi / 2, pi / 2, 4096)
    shape = shapely.Polygon(np.column_stack([np.cos(t), np.sin(t)]))
    for i, j in [(0, 3), (8, 9)]:
        _, v0, phi0 = pair(i, j, m.state.placements)
        errors = []
        for v in np.linspace(v0 - 0.001, v0 + 0.001, 31):
            for phase, _ in LIMITS:
                phi = phase + round(phi0) - 1
                u = threshold(phi, v)
                turn = t + phi * 1e-6
                arc = np.column_stack([u * 1e-6 - np.cos(turn), v - np.sin(turn)])
                moving = shapely.Polygon(arc)
                area = shapely.intersection(shape, moving).area
                length = shapely.intersection(shapely.boundary(shape), moving).length
                errors.append((area - 1e-6) * 1e6 / length)
        print("contact", i, j, "tests", len(errors), "min", min(errors), "max", max(errors))
    print("CPU", time.process_time() - start)


if __name__ == "__main__":
    main()
