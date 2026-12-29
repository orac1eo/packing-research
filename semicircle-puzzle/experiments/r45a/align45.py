"""Fit one representative of each round 44 graph to each round 36 witness."""

import json
import os
import platform
import time
from pathlib import Path

import numpy as np
from _ledger import SCORER_COMMIT, now_utc, solver_digest
from r35b.control import signature
from scipy.optimize import linear_sum_assignment

from semipack.geometry import PairTable, containment, pair_clearance
from semipack.io import read_candidate, sha256_file

HERE = Path("experiments/r45a")
RUNS = Path("experiments/runs")
OUT = RUNS / "r45a_align"
INPUTS = [RUNS / f"r36a_strict/{k}.json" for k in "ab"] + [RUNS / "r44d_distance/result.json"]
PAIRS = PairTable.upper(15)
WEIGHTS = (0.04, 0.35, 1.0)
DIRECTIONS = 192
K = 4 / (3 * np.pi)
TOL = 1e-4


def save(path: Path, report: dict) -> None:
    path.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


def manifest(out: Path, method: str, hypothesis: str, seed: int | str, paths: list, **args) -> None:
    assert os.getenv("OPENBLAS_NUM_THREADS") == os.getenv("OMP_NUM_THREADS") == "1"
    out.mkdir()
    save(
        out / "manifest.json",
        {
            "method": method,
            "hypothesis": hypothesis,
            "seed": seed,
            "created_utc": now_utc(),
            "scorer_commit": SCORER_COMMIT,
            "solver_revision": solver_digest(),
            "threads": 1,
            "machine": platform.machine(),
            "processor": next(
                row.split(":", 1)[1].strip()
                for row in Path("/proc/cpuinfo").read_text().splitlines()
                if row.startswith("model name")
            ),
            "sources": {str(p): sha256_file(p) for p in [HERE / "align45.py", *paths]},
            **args,
        },
    )


def references() -> dict[str, np.ndarray]:
    refs = {
        label: np.array([[p[k] for k in ("x", "y", "theta")] for p in read_candidate(path)])
        for label, path in zip("ab", INPUTS[:2], strict=True)
    }
    fits = sorted(json.loads(INPUTS[-1].read_text())["fits"], key=lambda x: x["radius"])
    for fit in fits:
        if fit["signature"][1] != 31 or fit["min_gap"] <= 0:
            continue
        z = np.array(fit["placements"])
        z[:, :2] -= np.array(fit["center"])
        refs.setdefault(fit["signature"][0], z)
    assert len(refs) == 4
    return refs


def wrap(theta: np.ndarray) -> np.ndarray:
    return (theta + np.pi) % (2 * np.pi) - np.pi


def moments(z: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    n = np.exp(1j * z[:, 2])
    return z[:, 0] + 1j * z[:, 1] + K * n, n


def apply(z: np.ndarray, sign: int, angle: float, perm: list[int]) -> np.ndarray:
    q = z[perm].copy()
    p = np.exp(1j * angle) * (q[:, 0] + 1j * sign * q[:, 1])
    return np.column_stack([p.real, p.imag, wrap(sign * q[:, 2] + angle)])


def contacts(z: np.ndarray) -> np.ndarray:
    """Indices 0..104 denote pairs, 105..119 wall incidences."""
    wall = containment(z[:, :2], z[:, 2], np.zeros(2))
    return np.r_[pair_clearance(z[:, :2], z[:, 2], PAIRS), wall.max() - wall] <= TOL


def assignments(a: np.ndarray, b: np.ndarray, sign: int, weight: float):
    """Alternate minimum cost assignment and weighted planar Procrustes rotation."""
    p, u = moments(a)
    q, v = moments(b)
    if sign < 0:
        q, v = q.conj(), v.conj()
    cross = np.outer(p, q.conj()) + weight * np.outer(u, v.conj())
    ids = np.arange(len(a))
    visited = set()
    for phi in np.arange(DIRECTIONS) * (2 * np.pi / DIRECTIONS):
        turn = np.exp(1j * phi)
        while True:
            perm = tuple(linear_sum_assignment(-(turn.conj() * cross).real)[1].tolist())
            if perm in visited:
                break
            visited.add(perm)
            angle = float(np.angle(cross[ids, perm].sum()))
            turn = np.exp(1j * angle)
            # A fixed assignment after the update is a local minimum.
            repeat = linear_sum_assignment(-(turn.conj() * cross).real)[1]
            if tuple(repeat) == perm:
                yield angle, list(perm)
                break


def aligned(a: np.ndarray, b: np.ndarray) -> list[dict]:
    p, u = moments(a)
    aa = contacts(a)
    result = {}
    for sign in (1, -1):
        for weight in WEIGHTS:
            for angle, perm in assignments(a, b, sign, weight):
                z = apply(b, sign, angle, perm)
                bb = contacts(z)
                q, v = moments(z)
                error = float(np.sqrt(np.mean(abs(p - q) ** 2 + 0.35 * abs(u - v) ** 2)))
                diffs = np.flatnonzero(aa ^ bb)
                pair = diffs[diffs < PAIRS.count]
                wall = diffs[diffs >= PAIRS.count] - PAIRS.count
                changed = np.unique(np.r_[PAIRS.i[pair], PAIRS.j[pair], wall])
                key = (sign, *perm)
                if key in result and result[key]["error"] <= error:
                    continue
                result[key] = {
                    "angle": angle,
                    "sign": sign,
                    "perm": perm,
                    "weight": weight,
                    "error": error,
                    "shared": np.flatnonzero(aa & bb).tolist(),
                    "shared_pairs": int((aa & bb)[: PAIRS.count].sum()),
                    "shared_walls": int((aa & bb)[PAIRS.count :].sum()),
                    "changes": np.column_stack((PAIRS.i[pair], PAIRS.j[pair])).tolist(),
                    "wall_changes": wall.tolist(),
                    "changed": changed.tolist(),
                }
    return sorted(result.values(), key=lambda d: d["error"])


def main() -> None:
    manifest(
        OUT,
        "Planar assignment and rotation fits of centroids and orientations, both chiralities",
        "At least one alignment preserves 24 or more of the 30 pair contacts.",
        "deterministic",
        [*INPUTS, Path("experiments/r35b/control.py")],
        budget_cpu_s=20,
        directions=DIRECTIONS,
        weights=WEIGHTS,
        contact_tolerance=TOL,
    )
    cpu, wall = time.process_time(), time.monotonic()
    refs = references()
    result = {}
    for label, z in refs.items():
        r = float(containment(z[:, :2], z[:, 2], np.zeros(2)).max())
        result[label] = {"radius": r, "signature": signature(z, np.zeros(2), r)}
    fits = []
    for a in "ab":
        for b in list(refs)[2:]:
            choices = aligned(refs[a], refs[b])
            print(a, b, len(choices), choices[0], flush=True)
            fits.extend({"target": a, "donor": b, **rec} for rec in choices)
    save(OUT / "alignments.json", {"fits": fits})
    save(
        OUT / "result.json",
        {
            "inputs": result,
            "alignments": len(fits),
            "most_shared_pairs": max(d["shared_pairs"] for d in fits),
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.monotonic() - wall,
        },
    )


if __name__ == "__main__":
    main()
