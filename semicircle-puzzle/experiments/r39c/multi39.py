"""Measure alternative integer core choices at the round 37 orientations."""

import ctypes
import json
import resource
import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np
from _ledger import now_utc
from alternate import prices
from bank import dual_coefficients
from paired import LEADER, RUNS, SOURCE, A, B, Paired, printed, sha256_file, write_report

HERE = Path("experiments/r39c")
CPP = HERE / "angles.cpp"
OUT = RUNS / "r39c_multi"
POOL = OUT / "second.npy"


def cpu():
    children = resource.getrusage(resource.RUSAGE_CHILDREN)
    return time.process_time() + children.ru_utime + children.ru_stime


def select(angles, g, lib):
    rows = prices(g.model, (LEADER - g.model.state.radius) * 1e6)
    dual = dual_coefficients(rows)
    if rows.shape != (11, 5) or dual.shape != (6, 4):
        raise ValueError("Unexpected number of contact prices or dual rows")
    kernel = lib.selected
    ptr = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    kernel.argtypes = [
        np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS"),
        ctypes.c_int,
        ptr,
        ptr,
        ptr,
        ptr,
    ]
    kernel.restype = None
    out = np.zeros((len(angles), 4, 6))
    kernel(np.ascontiguousarray(angles, dtype=np.int32), len(angles), g.original, rows, dual, out)
    ix, rank = np.nonzero(out[:, :, 0] < 0.192)
    bank = np.column_stack((angles[ix], out[ix, rank]))
    counts = np.bincount(ix, minlength=len(angles))
    return printed(g.original, bank), np.bincount(counts, minlength=5).tolist()


def alternatives(original, candidates, price):
    """Return the best primary and all strictly different positions at each orientation."""
    order = np.lexsort((price, candidates[:, 0]))
    grid = candidates[order]
    _, ix, inv = np.unique(grid[:, 0], return_index=True, return_inverse=True)
    primary = ix[inv.ravel()]
    movement = grid[:, 1:9] != grid[primary, 1:9]
    moved = movement.reshape(-1, 4, 2).any(axis=2)
    changed = moved.any(axis=1)
    original_ids = np.flatnonzero(changed)
    keys = {tuple(row) for row in original}
    fresh = np.array([tuple(grid[j]) not in keys for j in original_ids], dtype=bool)
    selected = original_ids[fresh]
    result = {
        "distinct_orientations": len(ix),
        "primary": len(ix),
        "multiple_positions": len(np.unique(grid[changed, 0])),
        "only_tilt_changed": int(sum((np.arange(len(grid)) != primary) & ~changed)),
        "changed_position_count": int(sum(changed)),
        "fresh": int(sum(fresh)),
        "moved_relative_centers": moved[selected].sum(axis=0).tolist(),
        "by_movement_count": np.bincount(moved[selected].sum(axis=1), minlength=5).tolist(),
    }
    chosen = selected[np.argsort(price[order[selected]], kind="stable")]
    return order[chosen], order[primary[chosen]], result


def main():
    start, c = time.perf_counter(), cpu()
    OUT.mkdir()
    files = [
        A,
        B,
        SOURCE,
        CPP,
        HERE / "multi39.py",
        Path("experiments/r24/four.cpp"),
        Path("experiments/r15/profile.cpp"),
    ]
    write_report(
        OUT / "manifest.json",
        {
            "started": now_utc(),
            "method": "Four assignments per shell and signed angle",
            "hypothesis": "One-core pruning discards at least 1000 center patterns outside the paired shortlist.",
            "budget_cpu_s": 40,
            "inputs": {str(p): sha256_file(p) for p in files},
        },
    )
    archived = np.load(SOURCE)
    angles = np.unique(archived[:, 0])
    models = [Paired(k) for k in (0, 1)]
    with tempfile.TemporaryDirectory() as tmp:
        name = Path(tmp) / "angle.so"
        subprocess.run(
            ["c++", "-O3", "-fPIC", "-std=c++17", "-shared", CPP, "-o", name], check=True
        )
        lib = ctypes.CDLL(str(name))
        results = [select(angles, g, lib) for g in models]
    candidates = np.unique(np.vstack([v[0] for v in results]), axis=0)
    costs = np.vstack(
        [np.column_stack([g.price(z) for g in models]) for z in np.array_split(candidates, 20)]
    )
    price = costs.min(axis=1)
    eligible = price < 1
    candidates, costs, price = candidates[eligible], costs[eligible], price[eligible]
    ix, base, summary = alternatives(archived, candidates, price)
    np.save(POOL, candidates[ix])
    np.save(OUT / "primary.npy", candidates[base])
    np.save(OUT / "prices.npy", costs[ix])
    result = {
        "input_angles": len(angles),
        "histograms": [row[1] for row in results],
        "deduplicated_eligible": len(candidates),
        "failed_repricing": int(sum(~eligible)),
        "price_quantiles": np.quantile(price[ix], [0, 0.1, 0.5, 0.9, 1]).tolist(),
        **summary,
        "sha256": sha256_file(POOL),
        "cpu_s": cpu() - c,
        "wall_s": time.perf_counter() - start,
    }
    write_report(OUT / "result.json", result)
    print(json.dumps(result))


if __name__ == "__main__":
    main()
