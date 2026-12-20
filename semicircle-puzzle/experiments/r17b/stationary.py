"""Diagnose a stationary point on the unrounded 41-contact equality branch."""

import time
from pathlib import Path

from curvature import OUT, SHIFT, Reference, np, restore, write_report
from r13c_stress import analytic_response, constraints, flexes, stresses

from semipack.io import sha256_file


def refine(model):
    history = []
    for step in range(10):
        a, scale = constraints(model, np.zeros(45))
        weights = stresses(a)
        basis = flexes(a)
        response = analytic_response(model, scale, weights, basis)
        h = np.array(response["weighted_curvature"])
        h = (h + h.T) / 2
        move = np.linalg.solve(h, -basis[-1])
        history.append(
            {
                "radius": model.state.radius,
                "radius_slope": float(np.linalg.norm(basis[-1])),
                "force_residual": float(np.linalg.norm(weights @ a[:, :45])),
                "stress_min": float(min(weights)),
                "eigenvalues": response["eigenvalues"],
                "step": float(np.linalg.norm(move)),
                "max_area_residual": float(max(abs(model.limit)) * 1e-6),
                "max_wall_residual": float(max(abs(model.wall_error)) * 1e-6),
            }
        )
        if np.linalg.norm(move) < 1e-10 or step == 9:
            break
        trial, _ = restore(model, basis, move)
        if trial is None:
            raise ValueError("Could not restore the Newton update")
        model = trial
    return history


def main():
    start, cpu = time.perf_counter(), time.process_time()
    history = refine(Reference(SHIFT).model)
    result = {
        "method": "Tangent Newton diagnostic with contact restoration",
        "source_sha256": sha256_file(Path(__file__)),
        "history": history,
        "search_wall_s": time.perf_counter() - start,
        "search_cpu_s": time.process_time() - cpu,
    }
    write_report(OUT / "stationary.json", result)
    print(history[-1])


if __name__ == "__main__":
    main()
