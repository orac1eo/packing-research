"""Certify small projected motion in an explicitly rounded linear contact model.

This verifies a linear statement with rational arithmetic and an uncertainty
interval. It does not certify any of the nonlinear polygon derivatives.
"""

from __future__ import annotations

import argparse
import json
from math import isqrt
from pathlib import Path

PROOF = Path("experiments/r14c_mobility.json")
SCALE = 10**12
ERROR = 10**3  # entrywise uncertainty of 1e-9 in the normalized matrix
CORE = (1, 2, 8, 9, 11)
TARGETS = [k for i in CORE for k in (3 * i, 3 * i + 1)] + [29, 45]


def propose() -> dict:
    import numpy as np
    from r13c_stress import constraints, make_model

    from semipack.io import sha256_file

    model = make_model()
    a, _ = constraints(model, np.zeros(45))
    a = np.vstack((a[:, [*range(45), 47]], np.eye(46)[5]))
    y = np.linalg.lstsq(a.T, np.eye(46)[TARGETS].T, rcond=None)[0].T

    def rounded(array):
        return np.rint(array * SCALE).astype(np.int64).tolist()

    local_rows = [3, 4, 5, 7, 21, 23, 30, 31, 33, 38, 39]
    m = a[np.ix_(local_rows, TARGETS[:-1])]
    return {
        "source": "experiments/runs/r9b_angles/joint.json",
        "source_sha256": sha256_file("experiments/runs/r9b_angles/joint.json"),
        "scale": SCALE,
        "error": ERROR,
        "targets": TARGETS,
        "matrix": rounded(a),
        "multipliers": rounded(y),
        "core_rows": local_rows,
        "inverse": rounded(np.linalg.inv(m)),
    }


def verify(data: dict) -> dict:
    """Bound movement in each selected coordinate for any unit tangent."""
    a = data["matrix"]
    if (
        data["scale"] != SCALE
        or data["error"] != ERROR
        or data["targets"] != TARGETS
        or any(
            type(x) is not int
            for block in (a, data["multipliers"], data["inverse"])
            for row in block
            for x in row
        )
        or len(a) != 42
        or any(len(row) != 46 for row in a)
    ):
        raise ValueError("Unexpected contact system")
    caps = []
    for k, y in zip(TARGETS, data["multipliers"], strict=True):
        error = ERROR * sum(map(abs, y))
        total = 0
        for j, col in enumerate(zip(*a, strict=True)):
            r = (SCALE**2 if k == j else 0) - sum(u * v for u, v in zip(col, y, strict=True))
            total += (abs(r) + error) ** 2
        caps.append((isqrt(total) + SCALE) // SCALE)
    m = [[a[i][j] for j in TARGETS[:-1]] for i in data["core_rows"]]
    inverse = data["inverse"]
    max_residual = 0
    if len(m) != 11 or len(inverse) != 11:
        raise ValueError("Unexpected core system")
    for i, row in enumerate(inverse):
        residual = 0
        for j, col in enumerate(zip(*m, strict=True)):
            value = sum(u * v for u, v in zip(row, col, strict=True))
            residual += abs(value - (SCALE**2 if i == j else 0)) + ERROR * sum(map(abs, row))
        max_residual = max(max_residual, residual)
    norm = max(sum(map(abs, row)) for row in inverse)
    if max_residual >= SCALE**2 or norm * SCALE > 9 * (SCALE**2 - max_residual):
        raise ValueError("Unable to bound the core inverse")
    if max(caps[:-1]) > 61000000 or caps[-1] > 28000000:
        raise ValueError(f"Projection certificate failed {caps}")
    return {
        "core_inverse_infinity_bound": 9,
        "projected_coordinate_bounds_units_1e-12": caps,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    args = parser.parse_args()
    proof = propose() if args.generate else json.loads(PROOF.read_text())
    result = verify(proof)
    if args.generate:
        PROOF.write_text(json.dumps(proof, indent=2) + "\n")
    print(json.dumps(result, indent=2))
