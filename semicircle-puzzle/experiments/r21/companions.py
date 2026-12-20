"""Measure the cost of integral neighbors in the round 21 contact projection."""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np
from _ledger import now_utc
from pilot import BASE, POOL, sha256_file, write_report
from scipy.optimize import linprog
from slices import FREE, LIFT, THREE, Slices
from support import GRID, OUT, TARGET, poses

COORDS = np.delete(FREE, THREE)
FIVE = np.flatnonzero(np.isin(COORDS, [15, 16]))
STAGES = {
    "continuous": (),
    "center": (0, 1),
    "pose": (0, 1, 2),
    "flats": (0, 1, 2, 9, 10),
    "neighbors": (0, 1, 2, 9, 10, 18, 19, 20, 21, 22, 23),
    "all": tuple(range(45)),
}
CONTROL = 2.948526931599013 + 0.0004 / GRID


def linear_problem(model: Slices, target: float) -> tuple[np.ndarray, np.ndarray]:
    """Express contact inequalities in increments relative to the accepted grid."""
    base, x, D = model.fixed(np.load(POOL)[37611])
    delta = poses() - base
    delta[:, :2] -= delta[1, :2]
    k = delta.ravel()[FREE]
    diff = delta[3, 2] - delta[0, 2]
    penalty = dict(model.angles(base, 3))[diff]
    a = model.a[:, :45]
    rhs = model.b - a @ (x + D @ k)
    rhs[30:] += (target - model.model.state.radius) * GRID
    rhs[0] -= penalty
    # Two free coordinates translate the enclosing disk. The last bounds motion.
    rows = np.column_stack((a @ D @ LIFT, model.a[:, 45:47], np.zeros(41)))
    companion = np.delete(np.eye(34)[:31], FIVE, axis=0)
    box = np.vstack((companion, -companion))
    box[:, -1] = -1
    return np.vstack((rows, box)), np.r_[rhs, np.zeros(len(box))]


def solve(problem, shift, stage, center=None):
    rows, rhs = problem
    bounds = [(-1200, 1200)] * 31 + [(None, None)] * 2 + [(0, 1200)]
    for i, val in zip(FIVE, shift, strict=True):
        bounds[i] = (val, val)
    if center is not None:
        bounds[:2] = [(val, val) for val in center]
    integral = np.r_[np.isin(COORDS, STAGES[stage]), [False] * 3]
    result = linprog(
        np.eye(34)[-1],
        rows,
        rhs,
        bounds=bounds,
        integrality=integral,
        options={"time_limit": 6, "mip_rel_gap": 0.0},
    )
    if result.status not in (0, 1, 2):
        raise RuntimeError(result.message)
    report = {
        "status": ["optimal", "limited", "infeasible"][result.status],
        "cost": result.fun,
        "lower": result.fun if result.success else result.get("mip_dual_bound"),
    }
    if result.x is not None:
        assert (rows @ result.x - rhs).max() < 2e-6
        vals = result.x[integral]
        assert np.all(abs(vals - np.rint(vals)) < 2e-6)
        report["pose0"] = result.x[:3].tolist()
    return report


def main(out: Path) -> None:
    start, cpu = time.perf_counter(), time.process_time()
    out.mkdir()
    bank = OUT / "projected.json"
    shifts = [[0, 0], [1, 0]] + [r[:2] for r in json.loads(bank.read_bytes())[:7] if r[0] != 1]
    paths = [
        BASE,
        POOL,
        bank,
        Path(__file__).relative_to(Path.cwd()),
        Path("experiments/r21/support.py"),
    ]
    write_report(
        out / "manifest.json",
        {
            "created_utc": now_utc(),
            "budget_cpu_s": 150,
            "threads": 1,
            "seed": "deterministic",
            "sources": {str(p): sha256_file(p) for p in paths},
            "target": TARGET,
            "control": CONTROL,
            "window": 1200,
            "center_window": 6,
            "shifts": shifts,
            "stages": STAGES,
            "mip_limit_s": 6,
            "plan": "experiments/round22.md",
        },
    )
    model = Slices(455, 0.008, 950)
    problem = linear_problem(model, float(TARGET))
    control = linear_problem(model, CONTROL)
    local = []
    for x in range(-6, 7):
        for y in range(-6, 7):
            r = solve(problem, (1, 0), "continuous", (x, y))
            if r["status"] == "optimal":
                local.append([x, y, r["cost"]])
            elif r["status"] != "infeasible":
                raise RuntimeError("Projection incomplete")
    runs = []
    result = {"local": sorted(local, key=lambda item: item[2]), "runs": runs}
    for shift in shifts:
        record = {"shift": shift}
        runs.append(record)
        for name in STAGES:
            if time.process_time() - cpu > 137:
                break
            record[name] = solve(control if shift == [0, 0] else problem, shift, name)
            if record[name]["status"] == "infeasible":
                break
        result.update(wall_s=time.perf_counter() - start, cpu_s=time.process_time() - cpu)
        write_report(out / "result.json", result)
        print(shift, {k: v["cost"] for k, v in record.items() if k != "shift"}, flush=True)
        if time.process_time() - cpu > 137:
            break


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    main(parser.parse_args().out)
