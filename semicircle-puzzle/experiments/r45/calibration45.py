"""Measure curvature errors in microunits along each pair's normal."""

import time
from pathlib import Path

import numpy as np
from _ledger import now_utc
from angles42 import read_grid
from curved import DATA, SCALE
from diagnose import chart
from paired import FIXED, RUNS, rotations, sha256_file, write_report
from pilot41 import BASE, BEST, SUPPORT, Shell
from recover40 import controls

from semipack.caps import ContactPatches
from semipack.geometry import PairTable

HERE = Path("experiments/r45")
OUT = RUNS / "r45c_normal"


def measure(rows: np.ndarray, pairs: PairTable, axes: np.ndarray) -> np.ndarray:
    """Distance to the cap along each frozen normal, with independent moving copies."""
    n = pairs.count
    idx = np.arange(n)
    poses = rows[np.r_[pairs.i, pairs.j]]
    original = poses[:n, :2].copy()
    patches = ContactPatches(poses, PairTable(idx, idx + n), 24e-6)

    def exceeds(t):
        poses[:n, :2] = original + axes * (t * 1e-6)[:, None]
        return patches.areas(poses) > 1e-6

    high = np.full(n, 20.0)
    low = -high
    if exceeds(low).any() or not exceeds(high).all():
        raise ValueError("Unbracketed normal displacement")
    for _ in range(25):
        mid = (low + high) / 2
        hit = exceeds(mid)
        low, high = np.where(hit, low, mid), np.where(hit, mid, high)
    return (low + high) / 2


def record(g: Shell, path: Path, score: float) -> dict:
    grid = read_grid(path)
    x = chart(g, grid)
    t = x @ g.modes / SCALE
    delta = round((grid[3, 2] - grid[0, 2]) * 1e6)
    cost = dict(g.penalties[np.sign(delta)])[delta]
    rhs = g.b - g.a[:, :45] @ x
    rhs[0] -= cost
    rhs[30:] += (score - g.model.state.radius) * 1e6
    translation, _ = g.translations(rhs[None, FIXED])
    weighted = (rhs - g.a[:, 45:47] @ translation[0]) * g.w
    free = np.delete(weighted, FIXED + g.fixed_pairs)
    pred = rhs[:30] - g.quad[:, :3] @ [t[0] ** 2, 2 * t[0] * t[1], t[1] ** 2]
    axes = g.a[:30, :45].reshape(30, 15, 3)[np.arange(30), g.model.pairs.i, :2]
    actual = measure(grid, g.model.pairs, axes @ rotations(grid[1, 2] * 1e6)[0])
    residual = actual - pred
    return {
        "path": str(path),
        "target": score,
        "modes": (t * SCALE).tolist(),
        "spread_norm": float(np.linalg.norm(np.r_[free - free.mean(), x @ g.fit_scale.T])),
        "sum_free": float(free.sum()),
        "linear_min": float(min(rhs[:30])),
        "pred_min": float(min(pred)),
        "actual_min": float(min(actual)),
        "max_abs_error": float(max(abs(residual))),
        "model_minus_actual": (-residual).tolist(),
        "limiting": int(np.argmin(actual)),
        "needed_pad": float(max(0, -min(pred[actual >= 0]))),
    }


def main():
    cases = [(k, p, score, "control") for k, p, score in controls()]
    cases.append((1, BASE, BEST, "control"))
    for k, pattern in enumerate(("r42a_recover/trial_*.json", "r24d_rejections/rejected_*.json")):
        cases.extend((k, p, SUPPORT, "miss") for p in sorted(RUNS.glob(pattern)))
    OUT.mkdir()
    start, cpu = time.perf_counter(), time.process_time()
    write_report(
        OUT / "manifest.json",
        {
            "started": now_utc(),
            "budget_cpu_s": 240,
            "method": "Independent polygon-normal clearance inversion",
            "hypothesis": "Weak-mode curvature errors exceed the current pair reserves.",
            "inputs": {
                str(p): sha256_file(p)
                for p in [HERE / "calibration45.py", DATA, *[p for _, p, _, _ in cases]]
            },
        },
    )
    records = []
    for branch in (0, 1):
        g = Shell(branch, 470, 1650)
        for k, p, score, group in cases:
            if k == branch:
                records.append(dict(branch=k, group=group, **record(g, p, score)))
    result = {
        "wall_s": time.perf_counter() - start,
        "cpu_s": time.process_time() - cpu,
        "grids": records,
    }
    write_report(OUT / "result.json", result)
    for k in (0, 1):
        group = [r for r in records if r["branch"] == k]
        print(k, len(group))
        for key in ("spread_norm", "max_abs_error", "needed_pad", "actual_min"):
            print(key, np.percentile([r[key] for r in group], [0, 50, 100]))


if __name__ == "__main__":
    main()
