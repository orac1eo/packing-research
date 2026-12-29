"""Check whether distinct matched fits have the radial reflection structure of the old pair."""

import json
import time

import numpy as np
from r45a.align45 import RUNS, manifest, save
from r46a.align46 import FILES, HERE, sources
from r46a.refit46 import CHECK
from scipy.optimize import linear_sum_assignment

OUT = RUNS / "r46a_switch"


def axial(z: np.ndarray):
    p = z[:, 0] + 1j * z[:, 1]
    n = np.exp(1j * z[:, 2])
    return p, n, (p * n.conj()).real


def match(a: np.ndarray, b: np.ndarray) -> dict:
    """Look for a permutation assigning each target to a rotation or a reflected rotation."""
    p, u, x = axial(a)
    q, v, y = axial(b)
    pair = np.maximum(abs(abs(q[:, None]) - abs(p)), abs(y[:, None] - x))
    rows, cols = linear_sum_assignment(pair)
    error = float(pair[rows, cols].max())
    if error > 0.002:
        return {"axial_error": error, "match": False}
    choices = pair <= 0.002
    direct = v[:, None] * u.conj()
    mirror = v[:, None] * u
    base = abs(q[:, None]) ** 2 + abs(p) ** 2 + 2
    cross = q[:, None] * p.conj() + direct
    reverse = q[:, None] * p + mirror
    loss = np.inf
    for t in direct[choices]:
        left = base - 2 * (cross * t.conjugate()).real
        for s in mirror[choices]:
            right = base - 2 * (reverse * s.conjugate()).real
            values = np.minimum(left, right)
            j = linear_sum_assignment(values)[1]
            total = values[rows, j].sum()
            if total < loss:
                loss = total
                perm, flipped = j, right[rows, j] < left[rows, j]
    weights = np.where(flipped, reverse[rows, perm], cross[rows, perm])
    angle = float(np.angle(weights[~flipped].sum()))
    reflected = float(np.angle(weights[flipped].sum()))
    turn = np.exp(1j * np.where(flipped, reflected, angle))
    centers = turn * np.where(flipped, p[perm].conj(), p[perm])
    normals = turn * np.where(flipped, u[perm].conj(), u[perm])
    delta = float(max(abs(centers - q).max(), abs(normals - v).max()))
    return {
        "axial_error": error,
        "target_to_source": perm.tolist(),
        "reflected_source_labels": perm[flipped].tolist(),
        "turn": angle,
        "axis": (reflected - angle) / 2,
        "maximum_error": delta,
        "match": delta < 1e-4,
    }


def main() -> None:
    fits = CHECK / "survivors.json"
    manifest(
        OUT,
        "Test radial reflection and rigid alignment of the nearest-radius non-parent fits",
        "The closest distinct exchanges preserve the radial data of the 28-pair source under a partial reflection.",
        "deterministic",
        [*FILES, fits, HERE / "align46.py", HERE / "switch46.py", HERE / "refit46.py"],
        budget_cpu_s=15,
        axial_tolerance=0.002,
        pose_tolerance=1e-4,
    )
    cpu, wall = time.process_time(), time.monotonic()
    base, refs, _ = sources()
    control = match(refs["a"], refs["b"])
    rows = json.loads(fits.read_text())["fits"]
    initial = json.loads(FILES[-1].read_text())["checks"]["fixed"]["source"]["radius"]
    checks = []
    for rec in sorted(rows, key=lambda r: abs(r["radius"] - initial)):
        if len(checks) >= 16 or time.process_time() - cpu > 12:
            break
        z = np.array(rec["placements"])
        z[:, :2] -= np.array(rec["center"])
        item = {k: rec[k] for k in ("mode", "seed", "trial", "signature", "radius")}
        checks.append({**item, **match(base, z)})
    save(
        OUT / "result.json",
        {
            "control": control,
            "matches": sum(r["match"] for r in checks),
            "checks": checks,
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.monotonic() - wall,
        },
    )


if __name__ == "__main__":
    main()
