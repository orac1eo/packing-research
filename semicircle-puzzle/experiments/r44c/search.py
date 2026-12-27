"""Coordinate exchanges on a finite dictionary of dihedral orbits."""

import argparse
import json
import os
import platform
import sys
import time
from datetime import UTC, datetime
from pathlib import Path

import numpy as np

from semipack.fast import soft_relax_c
from semipack.geometry import PairTable, pair_clearance
from semipack.io import read_candidate, sha256_file
from semipack.model import pack, unpack
from semipack.relax import al_polish, evaluate

PAIRS = PairTable.upper(15)
SOURCES = [Path(f"experiments/runs/r36a_strict/{key}.json") for key in "ab"]
N = 144
BUDGET = 300
CUT = 0.32
PROXY_LIMIT = 2.955


def save(path: Path, obj: dict) -> None:
    with path.open("x") as fp:
        json.dump(obj, fp, indent=2, allow_nan=False)
        fp.write("\n")


def base(path: Path) -> np.ndarray:
    return np.array([[p[k] for k in ("x", "y", "theta")] for p in read_candidate(path)])


def library(z: np.ndarray, n: int) -> tuple[np.ndarray, np.ndarray]:
    """Apply the same group of order 2n to every template, centered at zero."""
    x, y, t = np.repeat(z, 2 * n, axis=0).T
    sign = np.tile(np.repeat([1, -1], n), len(z))
    a = np.tile(np.arange(n), 2 * len(z)) * (2 * np.pi / n)
    c, s = np.cos(a), np.sin(a)
    poses = np.column_stack((c * x - s * sign * y, s * x + c * sign * y, a + sign * t))

    # Rotating the first pose to phase zero keeps its signed clearance.
    rows = np.arange(0, len(poses), n)
    pairs = PairTable(np.repeat(rows, len(poses)), np.tile(np.arange(len(poses)), len(rows)))
    gaps = pair_clearance(poses[:, :2], poses[:, 2], pairs)
    penalty = np.minimum(0.0, gaps).reshape(len(rows), -1, n) ** 2
    matrix = np.empty((len(poses), len(poses)))
    for j in range(n):
        matrix[j::n] = np.roll(penalty, j, axis=2).reshape(len(rows), -1)
    return poses, matrix


def exchange(cost: np.ndarray, initial: np.ndarray, orders: np.ndarray, reuse: bool) -> np.ndarray:
    """Greedily reduce the sum of squared violations of independent-set edges."""
    w = len(cost) // 15
    ids = initial.copy()
    energy = cost[ids].sum(axis=0)
    for order in orders:
        changed = False
        for i in order:
            energy -= cost[ids[i]]
            if reuse:
                j = energy.argmin()
            else:
                j = i * w + energy[i * w : (i + 1) * w].argmin()
            if energy[j] < energy[ids[i]] - 1e-12:
                ids[i] = j
                changed = True
            energy += cost[ids[i]]
        if not changed:
            break
    return ids


def fingerprint(z: np.ndarray) -> np.ndarray:
    """Sorted centroid distances, invariant under rigid motion and relabeling."""
    t = z[:, 2]
    g = z[:, :2] + 4 / (3 * np.pi) * np.column_stack((np.cos(t), np.sin(t)))
    return np.sort(np.linalg.norm(g[PAIRS.i] - g[PAIRS.j], axis=1))


def proposal(rng: np.random.Generator, n: int) -> tuple[np.ndarray, np.ndarray]:
    # Same starting vertices and visit order in both treatments.
    initial = np.arange(15) * 2 * n
    idx = rng.permutation(15)[: rng.integers(6, 16)]
    initial[idx] += rng.integers(2 * n, size=len(idx))
    return initial, np.array([rng.permutation(15) for _ in range(12)])


class Pool:
    """Refine competitive starts and the best diverse outliers in each treatment."""

    def __init__(self) -> None:
        self.entries: list[tuple[float, np.ndarray]] = []

    def admit(self, proxy: float, feature: np.ndarray) -> bool:
        if len(self.entries) == 24 and proxy >= self.entries[-1][0] and proxy > PROXY_LIMIT:
            return False
        for i, (r, f) in enumerate(self.entries):
            if np.max(np.abs(f - feature)) < 0.012:
                if proxy >= r:
                    return False
                self.entries.pop(i)
                break
        self.entries.append((proxy, feature))
        self.entries.sort(key=lambda p: p[0])
        del self.entries[24:]
        return True


def polish(x: np.ndarray, path: Path, refs: np.ndarray, ids: np.ndarray, trial: int) -> dict:
    y, _ = al_polish(x, PAIRS, 2e-8, mu=2e4, outer=20, maxiter=450, tol=1e-10)
    p, t, _ = unpack(y)
    z = np.column_stack((p, (t + np.pi) % (2 * np.pi) - np.pi))
    ev = evaluate(y, PAIRS, 0.0)
    distance = np.max(np.abs(refs - fingerprint(z)), axis=1)
    obj = {
        "trial": trial,
        "ids": ids.tolist(),
        "center": ev.center,
        "radius": ev.radius,
        "min_clearance": ev.min_clearance,
        "fingerprint_distances": distance.tolist(),
        "placements": z.tolist(),
    }
    save(path, obj)
    return obj


def run(seed: int, out: Path, limit: int | None) -> None:
    out.mkdir()
    sys.stdout = (out / "stdout.log").open("x")
    sys.stderr = (out / "stderr.log").open("x")
    src = SOURCES[seed - 4421]
    paths = [
        Path(__file__),
        *SOURCES,
        *Path("src/semipack").glob("*.py"),
        Path("src/semipack/_kernel.c"),
    ]
    hashes = {str(f): sha256_file(f) for f in sorted(paths)}
    save(
        out / "manifest.json",
        {
            "timestamp_utc": datetime.now(UTC).isoformat(),
            "hypothesis": "Allowing repeated templates yields a different polished layout within 0.0003 of the strict record.",
            "method": "Matched dihedral dictionary exchanges with and without template conservation, then free relaxation",
            "expected": "New centroid distance fingerprint and graph at radius below 2.948981",
            "input": str(src),
            "seed": seed,
            "source": hashes[str(Path(__file__))],
            "hashes": hashes,
            "hardware": platform.machine(),
            "threads": {
                key: os.getenv(key)
                for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")
            },
            "budget_s": BUDGET,
            "pairs_limit": limit,
            "rotations": N,
            "max_penetration": CUT,
            "proxy_limit": PROXY_LIMIT,
            "command": [sys.executable, *sys.argv],
        },
    )
    start, cpu = time.monotonic(), time.process_time()
    rng = np.random.default_rng(seed)
    refs = np.array([fingerprint(base(p)) for p in SOURCES])
    poses, cost = library(base(src), N)
    pools = {mode: Pool() for mode in ("reuse", "fixed")}
    counts = {mode: {"relaxed": 0, "repeated": 0, "polished": 0} for mode in pools}
    trial = 0
    with (out / "history.tsv").open("x") as fp:
        print("trial mode types max_depth energy proxy".replace(" ", "\t"), file=fp)
        while time.monotonic() - start < BUDGET - 7 and (limit is None or trial < limit):
            trial += 1
            initial, orders = proposal(rng, N)
            for mode, pool in pools.items():
                ids = exchange(cost, initial, orders, mode == "reuse")
                kinds = len(set(ids // (2 * N)))
                v = cost[ids[PAIRS.i], ids[PAIRS.j]]
                depth = np.sqrt(v.max())
                row = [trial, mode, kinds, depth, v.sum()]
                if depth > CUT:
                    print(*row, "", sep="\t", file=fp)
                    continue
                counts[mode]["relaxed"] += 1
                counts[mode]["repeated"] += int(kinds < 15)
                z = poses[ids]
                init = pack(z[:, :2], z[:, 2], 2.95)
                x, _ = soft_relax_c(init, (2.0, 20.0, 150.0, 1200.0), 110, 0.0)
                print(*row, x[-1], sep="\t", file=fp)
                p, t, _ = unpack(x)
                if pool.admit(x[-1], fingerprint(np.column_stack((p, t)))):
                    path = out / f"{mode}_{trial}.json"
                    obj = polish(x, path, refs, ids, trial)
                    counts[mode]["polished"] += 1
                    print(
                        mode,
                        trial,
                        kinds,
                        obj["radius"],
                        obj["min_clearance"],
                        min(obj["fingerprint_distances"]),
                        flush=True,
                    )
            if trial % 128 == 0:
                fp.flush()
    files = {p.name: sha256_file(p) for p in sorted(out.glob("*_*.json"))}
    save(
        out / "result.json",
        {
            "pairs": trial,
            "modes": counts,
            "history": sha256_file(out / "history.tsv"),
            "checkpoint_sha256": files,
            "wall_s": time.monotonic() - start,
            "cpu_s": time.process_time() - cpu,
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("seed", type=int, choices=[4421, 4422])
    parser.add_argument("out", type=Path)
    parser.add_argument("--limit", type=int)
    args = parser.parse_args()
    run(args.seed, args.out, args.limit)
