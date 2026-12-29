"""Transfer the best distinct geometry per treatment to the signed competition grid."""

import json
import resource
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
from r35b.control import signature
from r45a.align45 import HERE, PAIRS, RUNS, manifest, save, wrap
from r45a.exchange45 import MODES, SEEDS
from r45a.polish45 import POLISH, opposed, smooth
from scipy.optimize import nnls

from semipack.audit import audit_file
from semipack.caps import ContactPatches
from semipack.geometry import PairTable, containment, min_enclosing_circle, pair_clearance
from semipack.io import sha256_file
from semipack.model import pack
from semipack.tolerance import official_pair_areas

GRID = RUNS / "r45a_grid"
N = 8192
CAP = 0.999997e-6
BUDGET = 70
FRACTIONS = (1.0, 0.999, 0.997, 0.995, 0.992, 0.989, 0.985, 0.98, 0.97, 0.94, 0.85, 0.0)


def cpu() -> float:
    child = resource.getrusage(resource.RUSAGE_CHILDREN)
    return time.process_time() + child.ru_stime + child.ru_utime


def support(z: np.ndarray, radius: float) -> dict:
    """Local linear diagnostic on the unrounded strict fit, including both ends of a flat."""
    p, t = z[:, :2], z[:, 2]
    x = pack(p, t, radius)
    ids, signs = opposed(x)
    gaps, jac = smooth(x, ids, signs)
    active = abs(gaps) < 1e-7
    # The generic farthest-point row duplicates an endpoint on inward-facing arcs.
    active[105:120] &= p[:, 0] * np.cos(t) + p[:, 1] * np.sin(t) >= 0
    design = jac[active]
    stress, residual = nnls(design.T, np.eye(46)[-1], maxiter=1000)
    rank = int(np.linalg.matrix_rank(design, tol=1e-7))
    return {
        "opposed": np.column_stack((PAIRS.i[ids], PAIRS.j[ids])).tolist(),
        "double_wall": np.flatnonzero(active[120:135] & active[135:150]).tolist(),
        "active_indices": np.flatnonzero(active).tolist(),
        "active_rank": rank,
        "linear_nullity_without_rotation": 45 - rank,
        "nonnegative_stress": stress.tolist(),
        "stationarity_residual": float(residual),
    }


def phases(z: np.ndarray, samples: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Round rotated poses, then invert the rigid map to evaluate the local area model."""
    angles = (samples[:, 0] - 0.5) * 2 * np.pi
    c, s = np.cos(angles), np.sin(angles)
    turns = np.stack((c, s, -s, c), axis=1).reshape(-1, 2, 2)
    shifts = (samples[:, None, 1:] - 0.5) * 1e-6
    rows = np.empty((len(samples), 15, 3))
    rows[:, :, :2] = np.round(z[:, :2] @ turns + shifts, 6)
    rows[:, :, 2] = np.round(wrap(z[:, 2] + angles[:, None]), 6)
    back = np.empty_like(rows)
    back[:, :, :2] = (rows[:, :, :2] - shifts) @ turns.transpose(0, 2, 1)
    back[:, :, 2] = z[:, 2] + wrap(rows[:, :, 2] - angles[:, None] - z[:, 2])
    return rows, back


def project(base: np.ndarray, goal: np.ndarray, end: float) -> tuple[np.ndarray, dict]:
    rng = np.random.default_rng(SEEDS)
    samples = rng.random((N, 3))
    samples[0] = 0.5
    best, printout, trace = np.inf, None, []
    winner = None
    for fraction in FRACTIONS:
        z = base + fraction * (goal - base)
        rows, back = phases(z, samples)
        close = pair_clearance(z[:, :2], z[:, 2], PAIRS) < 1e-5
        pairs = PairTable(PAIRS.i[close], PAIRS.j[close])
        patch = ContactPatches(z, pairs, 1.2e-5)
        area = patch.areas(z)
        grad = patch.jacobian(z, pairs, 1e-9).reshape(-1, 45)
        estimates = area + (back - z).reshape(-1, 45) @ grad.T
        hit = np.flatnonzero(
            (estimates.max(axis=1) <= CAP) & (abs(rows[:, :, 2]).max(axis=1) <= np.pi)
        )
        flat = back[hit].reshape(-1, 3)
        radii = containment(flat[:, :2], flat[:, 2], np.zeros(2)).reshape(-1, 15).max(axis=1)
        checked = 0
        for idx in hit[np.argsort(radii)[:18]]:
            if checked > 0 and cpu() > end:
                break
            checked += 1
            if patch.areas(back[idx]).max() > CAP:
                continue
            p, t = rows[idx, :, :2], rows[idx, :, 2]
            _, _, r = min_enclosing_circle(p, t)
            if r >= best or official_pair_areas(p, t, PAIRS).max() > CAP:
                continue
            best, printout, winner = r, rows[idx], [fraction, int(idx)]
        trace.append([fraction, len(hit), checked])
        if printout is not None and (cpu() > end or fraction <= winner[0] - 0.006):
            break
    if printout is None:
        raise RuntimeError("No feasible signed phase")
    return printout, {"winner": winner, "screened": trace, "numerical_mec": best}


def validate(out: Path, mode: str, z: np.ndarray) -> dict:
    path = out / f"{mode}.json"
    lines = ['  {{"x": {:.6f}, "y": {:.6f}, "theta": {:.6f}}}'.format(*row) for row in z]
    path.write_text("[\n" + ",\n".join(lines) + "\n]\n")
    proc = subprocess.run(
        [".venv/bin/semipack", "validate", str(path)], text=True, capture_output=True, check=False
    )
    verdict = json.loads(proc.stdout)
    digest = sha256_file(path)
    save(
        out / f"{mode}.validation.json",
        {**verdict, "sha256": digest, "stderr": proc.stderr, "exit": proc.returncode},
    )
    audit = audit_file(path)
    save(out / f"{mode}.audit.json", audit)
    assert verdict == audit["official"]
    x, y, r = min_enclosing_circle(z[:, :2], z[:, 2])
    return {
        "path": str(path),
        "sha256": digest,
        "official": verdict,
        "strict_shape_status": audit["strict_shape_status"],
        "exact": audit["exact"],
        "signature": signature(z, np.array([x, y]), r),
    }


def main(out: Path) -> None:
    from branch import State, descend

    inputs = [
        POLISH / "survivors.json",
        POLISH / "result.json",
        HERE / "polish45.py",
        HERE / "exchange45.py",
        HERE / "grid45.py",
        Path("experiments/r35/branch.py"),
        Path("experiments/r35b/control.py"),
        Path("experiments/r7_strict.py"),
        Path("experiments/r7_contacts.py"),
        Path("experiments/r6_area.py"),
        Path("experiments/r12_search.py"),
    ]
    manifest(
        out,
        "Polygon SLSQP and interpolated signed-grid projections for each treatment",
        "A surviving graph with changed neighbors can close the competition gap after polygon fitting.",
        "4501,4502",
        inputs,
        budget_cpu_s=BUDGET,
        signed_phases=N,
        fractions=FRACTIONS,
        cap=CAP,
    )
    sys.stdout = (out / "stdout.log").open("x", buffering=1)
    sys.stderr = (out / "stderr.log").open("x", buffering=1)
    start, wall = cpu(), time.monotonic()
    data = json.loads(inputs[0].read_text())["fits"]
    checks = {}
    for j, mode in enumerate(MODES):
        fits = [r for r in data if r["mode"] == mode]
        if not fits:
            continue
        rec = min(fits, key=lambda r: r["radius"])
        base = np.array(rec["placements"])
        base[:, :2] -= np.array(rec["center"])
        state = State(base, np.zeros(2), rec["radius"])
        deadline = start + (j + 1) * BUDGET / 2
        goal, info = descend(state, time.process_time() + min(20, deadline - cpu() - 12))
        z = goal.placements.copy()
        z[:, :2] -= goal.center
        rows, screen = project(base, z, deadline - 8)
        check = validate(out, mode, rows)
        checks[mode] = {
            "source": {k: rec[k] for k in ("seed", "trial", "signature", "radius")},
            "strict_fit_support": support(base, rec["radius"]),
            "polygon": {**info, "placements": z.tolist()},
            "screen": screen,
            **check,
        }
        print(mode, info, screen, check)
        save(out / "checks.json", checks)
    valid = [r for r in checks.values() if r["official"]["valid"]]
    best = min(valid, key=lambda r: r["official"]["score"]) if valid else None
    result = {
        "checks": checks,
        "best_official_radius": best["official"]["score"] if best else None,
        "candidate_sha256": best["sha256"] if best else None,
        "strict_shape_status": best["strict_shape_status"] if best else None,
        "cpu_s": cpu() - start,
        "wall_s": time.monotonic() - wall,
    }
    save(out / "result.json", result)


if __name__ == "__main__":
    main(GRID)
