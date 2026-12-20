"""Fit a two-dimensional quadratic correction to linear contact slacks."""

import time
from pathlib import Path

from search import Reference, mode_basis, np, restore, write_report

from semipack.io import sha256_file

OUT = Path("experiments/runs/r17d_modes")
SHIFT = [450, 110]


def features(a, b):
    return np.array([a * a, 2 * a * b, b * b])


def sample(g, a, b):
    m, _ = restore(g.model, mode_basis(), np.array([a, b, 0, 0]) * 1e-6)
    if m is None:
        raise RuntimeError("Restoration failed")
    x = (m.state.placements - g.model.state.placements).ravel() * 1e6
    r = (m.state.radius - g.model.state.radius) * 1e6
    residual = g.b - g.a[:, :45] @ x
    residual[30:] += r
    return np.r_[residual, r]


def main():
    wall, cpu = time.perf_counter(), time.process_time()
    g = Reference(SHIFT)
    train = [(a, b) for a in (-350, 0, 350) for b in (-250, 0, 250) if a or b]
    # Symmetric pairs remove any linear radius cost.
    X = np.array([features(a, b) for a, b in train])
    Y = np.array([sample(g, a, b) for a, b in train])
    coef = np.linalg.lstsq(X, Y, rcond=None)[0]
    test = []
    for a in [-800, -500, -200, 150, 450, 750]:
        for b in [-550, -250, 0, 220, 510]:
            actual = sample(g, a, b)
            prediction = features(a, b) @ coef
            test.append(
                {
                    "a": a,
                    "b": b,
                    "min_linear_slack": float(min(actual[:30])),
                    "max_linear_error": float(max(abs(actual[:30]))),
                    "max_corrected_error": float(max(abs(actual[:30] - prediction[:30]))),
                    "radius_delta": float(actual[-1]),
                }
            )
    report = {
        "reference_radius": g.model.state.radius,
        "shift": SHIFT,
        "fit_points": train,
        "coefficients": coef.tolist(),
        "test": test,
        "script_sha256": sha256_file(Path(__file__)),
        "search_wall_s": time.perf_counter() - wall,
        "search_cpu_s": time.process_time() - cpu,
    }
    write_report(OUT / "result.json", report)
    print(report["reference_radius"], np.round(coef[:, :30].T * 1e6, 5))
    print("max error", max(r["max_corrected_error"] for r in test))


if __name__ == "__main__":
    main()
