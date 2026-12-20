"""Resolve the round 12 winner's quantization cost into weighted contact and wall slacks."""

from __future__ import annotations

import json
from pathlib import Path

from r13c import BASE, samples
from r13c_stress import constraints, make_model, stresses

# isort: split
import numpy as np

from semipack.io import sha256_file


def decompose() -> dict:
    model = make_model()
    x = samples(1301, 0)[0]
    angle = (x[2] - 0.5) * 2 * np.pi
    c, s = np.cos(angle), np.sin(angle)
    rotation = np.array([[c, s], [-s, c]])
    rows = np.array([[row[k] for k in ("x", "y", "theta")] for row in json.loads(BASE.read_text())])
    report = json.loads(Path("experiments/runs/r12c_wide_s1212/result.json").read_text())
    if report["candidate_sha256"] != sha256_file(BASE):
        raise ValueError("Round 12 incumbent changed")
    mec = report["official"]["mec"]
    delta = np.zeros(48)
    pose = delta[:45].reshape(15, 3)
    shift = x[:2] - 0.5
    pose[:, :2] = (rows[:, :2] * 1e6 - shift) @ rotation - model.state.placements[:, :2] * 1e6
    pose[:, 2] = (
        (rows[:, 2] + angle - model.state.placements[:, 2] + np.pi) % (2 * np.pi) - np.pi
    ) * 1e6
    delta[45:47] = (np.array(mec[:2]) * 1e6 - shift) @ rotation - model.state.center * 1e6
    delta[-1] = (mec[-1] - model.state.radius) * 1e6
    matrix, scale = constraints(model, np.zeros(45))
    weights = stresses(matrix)
    rhs = np.r_[model.limit / scale, -model.wall_error]
    contributions = weights * (rhs - matrix @ delta)
    residual = weights @ matrix[:, :45] @ delta[:45]
    np.testing.assert_allclose(
        contributions.sum() - weights @ rhs + residual, delta[-1], atol=1e-11
    )
    return {
        "radius_micro": delta[-1],
        "target_micro": weights @ rhs,
        "pose_residual_micro": residual,
        "contacts_micro": contributions[:30].sum(),
        "walls_micro": contributions[30:].sum(),
        "weighted_slacks_micro": contributions.tolist(),
    }


if __name__ == "__main__":
    print(json.dumps(decompose(), indent=2))
