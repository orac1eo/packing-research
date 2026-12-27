"""Compare fresh strict minima and project one signed grid per method and seed."""

from __future__ import annotations

import argparse
import json
import math
import resource
import subprocess
import sys
import time
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
from check_isomorphism import isomorphic
from r7_strict import polish
from starts44 import MODES, PERIOD, RUNS, write

from semipack.audit import audit_file
from semipack.caps import ContactPatches
from semipack.geometry import PairTable, min_enclosing_circle, pair_clearance
from semipack.io import read_candidate, sha256_file
from semipack.model import pack, unpack
from semipack.tolerance import official_pair_areas

PAIRS = PairTable.upper(15)
REFS = {b: RUNS / f"r36a_strict/{b}.json" for b in "ab"}
CUTOFF = 1e-4
DEPTH = 6


def cpu() -> float:
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    return time.process_time() + usage.ru_utime + usage.ru_stime


def graph(rows: np.ndarray) -> list:
    d = pair_clearance(rows[:, :2], rows[:, 2], PAIRS)
    a = [[None] * 15 for _ in range(15)]
    for i, j in zip(PAIRS.i[d < CUTOFF], PAIRS.j[d < CUTOFF], strict=True):
        a[i][j] = a[j][i] = "near"
    return a


def margins(rows: np.ndarray) -> np.ndarray:
    """Estimate depth at 94% area by closing each near pair in isolation."""
    g = pair_clearance(rows[:, :2], rows[:, 2], PAIRS, grad=True)
    k = np.flatnonzero(g.sd < 0.002)
    n = len(k)
    axes = np.column_stack((g.ux[k], g.uy[k]))
    q = rows[np.r_[PAIRS.i[k], PAIRS.j[k]]].copy()
    q[n:, :2] -= axes * g.sd[k, None]
    model = ContactPatches(q, PairTable(np.arange(n), n + np.arange(n)), 0.002)
    lower, upper = np.zeros(n), np.full(n, 0.0015)
    for _ in range(15):
        mid = (lower + upper) / 2
        shifted = q.copy()
        shifted[n:, :2] -= axes * mid[:, None]
        small = model.areas(shifted) < 0.94e-6
        lower[small] = mid[small]
        upper[~small] = mid[~small]
    result = np.full(PAIRS.count, 2e-6)
    result[k] -= lower
    return result


def rows_of(x: np.ndarray) -> np.ndarray:
    p, t, _ = unpack(x)
    return np.column_stack((p, (t + np.pi) % (2 * np.pi) - np.pi))


def printed(rows: np.ndarray, log: list, deadline: float) -> np.ndarray:
    x = pack(rows[:, :2], rows[:, 2], min_enclosing_circle(rows[:, :2], rows[:, 2])[2])
    m = margins(rows)
    for step in range(4):
        fit = polish(x, m, deadline)
        p = np.round(rows_of(fit.x), 6)
        areas = official_pair_areas(p[:, :2], p[:, 2], PAIRS)
        log.append({"step": step, "max_polygon_area": float(areas.max()), "fit": fit.message})
        if areas.max() < 1e-6:
            return p
        missed = areas >= 0.99e-6
        m[missed] = np.minimum(2e-6, m[missed] * 0.75 + 2e-6)
    return np.round(rows_of(polish(x, 5e-6, deadline).x), 6)


def verify(out: Path, label: str, p: np.ndarray) -> dict:
    path = out / (label + ".json")
    records = ['  {{"x": {:.6f}, "y": {:.6f}, "theta": {:.6f}}}'.format(*tuple(row)) for row in p]
    path.write_text("[\n" + ",\n".join(records) + "\n]\n")
    cmd = [str(Path(sys.executable).with_name("semipack")), "validate", str(path)]
    run = subprocess.run(cmd, check=False, capture_output=True, text=True)
    data = json.loads(run.stdout)
    data.update(candidate_sha256=sha256_file(path), stderr=run.stderr)
    write(path.with_suffix(".validation.json"), data)
    audit = audit_file(path)
    write(path.with_suffix(".audit.json"), audit)
    assert audit["official"]["score"] == data["score"]
    return {**data, "strict_shape_status": audit["strict_shape_status"]}


def inspect(out: Path, source: Path, refs: dict) -> dict:
    data = json.loads(source.read_text())
    name = source.parent.name + "_" + source.stem
    log = []
    start = cpu()
    best = None
    for trial in data["relaxed"][:DEPTH]:
        if cpu() - start > 8 and best is not None:
            break
        x = np.array(trial["state"])
        fit = polish(x, 2e-8, math.inf)
        rows = rows_of(fit.x)
        sd = pair_clearance(rows[:, :2], rows[:, 2], PAIRS)
        if sd.min() <= 0:
            fit = polish(x, 5e-6, math.inf)
            rows = rows_of(fit.x)
            sd = pair_clearance(rows[:, :2], rows[:, 2], PAIRS)
        radius = min_enclosing_circle(rows[:, :2], rows[:, 2])[2]
        adj = graph(rows)
        matches = [b for b, ref in refs.items() if isomorphic(adj, ref) is not None]
        row = {
            "step": trial["step"],
            "soft": x[-1],
            "radius": radius,
            "clearance": sd.min(),
            "contacts": int((sd < CUTOFF).sum()),
            "matches": matches,
            "fit": fit.message,
        }
        log.append(row)
        if sd.min() > 0 and (best is None or radius < best["radius"]):
            best = {**row, "placements": rows.tolist()}
    if best is None:
        raise ValueError("No separated fit among screened minima")
    write(out / (name + ".continuous.json"), best)
    grid_log = []
    grid = printed(np.array(best["placements"]), grid_log, math.inf)
    valid = verify(out, name, grid)
    result = {
        "screen": log,
        "projection": grid_log,
        "strict_radius": best["radius"],
        "matches": best["matches"],
        "printed": valid,
        "cpu_s": cpu() - start,
    }
    write(out / (name + ".summary.json"), result)
    return result


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--suffix", default="")
    args = parser.parse_args()
    t, start = time.monotonic(), cpu()
    out = RUNS / ("r44b_check" + args.suffix)
    out.mkdir()
    files = [RUNS / f"r44b_s{seed}{args.suffix}/{m}.json" for seed in (4411, 4412) for m in MODES]
    sources = [
        Path("experiments/r44b/check44.py"),
        Path("experiments/r44b/starts44.py"),
        Path("experiments/r7_strict.py"),
        Path("experiments/check_isomorphism.py"),
    ]
    sources.extend(sorted(Path("src/semipack").glob("*.py")))
    sources.append(Path("src/semipack/_kernel.c"))
    write(
        out / "manifest.json",
        {
            "started": datetime.now(UTC).isoformat(),
            "budget_cpu_s": 120,
            "threads": 1,
            "hypothesis": "Fresh starts yield a new near-neighbor graph within 0.0001 of the strict record.",
            "method": "SLSQP clearance fit and independent contact penetration estimates",
            "seed": [4411, 4412],
            "cutoff": CUTOFF,
            "max_fits_per_group": DEPTH,
            "scorer_commit": "78a78626f098cd236f3a09bb2cb242f72951599d",
            "solver_sha256": sha256_file(sources[0]),
            "inputs": {str(p): sha256_file(p) for p in files + list(REFS.values()) + sources},
        },
    )
    refs = {
        b: graph(np.array([[r["x"], r["y"], r["theta"]] for r in read_candidate(path)]))
        for b, path in REFS.items()
    }
    report = {}
    for p in files:
        if cpu() - start >= 100:
            break
        report[str(p)] = inspect(out, p, refs)
    matched = {}
    for a, b in zip(files[::2], files[1::2], strict=True):
        data = [json.loads(f.read_text()) for f in (a, b)]
        complete = min(x["steps"] for x in data) // PERIOD
        values = np.array([[r["best"] for r in x["blocks"][:complete]] for x in data])
        initial = np.array([[min(r["starts"]) for r in x["blocks"][:complete]] for x in data])
        matched[a.parent.name] = {
            "complete_pairs": complete,
            "fan_wins": int(sum(values[0] < values[1])),
            "median_soft": np.median(values, axis=1).tolist(),
            "fan_initial_wins": int(sum(initial[0] < initial[1])),
            "median_initial": np.median(initial, axis=1).tolist(),
        }
    write(
        out / "result.json",
        {
            "methods": report,
            "blocks": matched,
            "cpu_s": cpu() - start,
            "wall_s": time.monotonic() - t,
        },
    )


if __name__ == "__main__":
    main()
