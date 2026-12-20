"""Pressure error of fractional relative-angle branches under soft motion."""

import json
import time
from pathlib import Path

from r14a import mode_basis, restore
from tilt import constraints, cos, make_model, np, pair, pi, shapely, sin

LIMITS = [
    (-0.34641021, 0.05433641),
    (0.65358979, 0.00488085),
    (1.65358979, 0.12145406),
    (-0.65358979, 0.06952815),
    (0.34641021, 0.02007259),
    (1.34641021, 0.05608801),
]


def main():
    start = time.process_time()
    diag = json.loads(Path("experiments/runs/r17d_modes/result.json").read_text())
    basis = mode_basis()
    ref, _ = restore(make_model(), basis, np.array([450, 110, 0, 0]) * 1e-6)
    initial = ref.state.placements
    p, _ = constraints(ref, np.zeros(45))
    tilt = pair(0, 3, initial)[2]
    coeff = np.array(diag["coefficients"])[:, 0]
    t = np.linspace(-pi / 2, pi / 2, 4096)
    shape = shapely.Polygon(np.column_stack([np.cos(t), np.sin(t)]))
    # At the predicted normal threshold, measure residual in area divided by arc length.
    errors = []
    for row in diag["test"]:
        a, b = row["a"], row["b"]
        m, _ = restore(ref, basis, np.array([a, b, 0, 0]) * 1e-6)
        x = m.state.placements
        _, v, _ = pair(0, 3, x)
        y = x[0, 2]
        n = np.array([cos(y), sin(y)])
        delta = (x - initial).ravel() * 1e6
        quadratic = coeff @ [a * a, 2 * a * b, b * b]
        results = []
        for phi, cost in LIMITS:
            delta[11] = delta[2] + phi - tilt
            delta[9:11] = delta[:2] + 1e6 * (
                (initial[0, :2] - initial[3, :2]) + v * np.array([-sin(y), cos(y)])
            )
            u = -(p[0, :45] @ delta + quadratic + cost) / (p[0, 9:11] @ n)
            turn = t + phi * 1e-6
            arc = np.column_stack([u * 1e-6 - np.cos(turn), v - np.sin(turn)])
            moving = shapely.Polygon(arc)
            area = shapely.intersection(shape, moving).area
            length = shapely.intersection(shapely.boundary(shape), moving).length
            results.append((area - 1e-6) * 1e6 / length)
        errors.append(results)
    e = np.asarray(errors)
    print("pairs tested", e.size)
    print("tilt, penalty, median absolute error, minimum signed error, maximum signed error")
    for k, (phi, cost) in enumerate(LIMITS):
        print(phi, cost, np.median(abs(e[:, k])), e[:, k].min(), e[:, k].max())
    print("CPU", time.process_time() - start)


if __name__ == "__main__":
    main()
