"""Rank radius matches by the slack available in a continuous contact projection."""

from __future__ import annotations

import json
import sys
import time
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
from directions import FixedSupport
from project import PAIRS
from radius import POOL, SOURCE, digest, save
from scipy.optimize import linprog
from slices import THREE


def margins(g, anchor: np.ndarray, target: float) -> list[float | None]:
    """Maximize weighted slack of movable contacts at each of three relative tilts."""
    base, x, D = g.fixed(anchor)
    a = g.a[:, :45]
    margin = np.zeros(41)
    active = np.r_[PAIRS, 30 + np.flatnonzero(~np.isin(g.model.wall_ids, [1, 2, 5, 8, 9, 11]))]
    margin[active] = 1 / g.w[active]
    mat = np.column_stack([a @ D @ g.lift, g.a[:, 45:47], margin])
    bounds = [(-1200, 1200)] * g.lift.shape[1] + [(None, None)] * 3
    cost = -np.eye(len(bounds))[-1]
    scores = []
    for step, penalty in g.angles(base, 3):
        rhs = g.b - a @ (x + D[:, THREE] * step)
        rhs[30:] += (target - g.model.state.radius) * 1e6 + 0.0004
        rhs[0] -= penalty
        ans = linprog(cost, mat, rhs, bounds=bounds)
        if ans.status not in (0, 2):
            raise RuntimeError(ans.message)
        scores.append(-ans.fun if ans.success else None)
    return scores


def main(root: Path):
    wall, start = time.perf_counter(), time.process_time()
    out = root / "ranking"
    out.mkdir()
    paths = [
        SOURCE,
        POOL,
        root / "marker.json",
        root / "control.json",
        Path(__file__),
        Path("experiments/r21/directions.py"),
        Path("experiments/r19/slices.py"),
    ]
    save(
        out / "manifest.json",
        {
            "created_utc": datetime.now(UTC).isoformat(),
            "cpu_s_budget_within_arm_A": 60,
            "threads": 1,
            "seed": "deterministic",
            "revision": "d8b5d61",
            "method": "Rank fixed-wall hits by weighted slack on the movable contacts",
            "expected": "Recover R15 with positive slack and identify poor matches",
            "allowance_micro": 0.0004,
            "box_micro": 1200,
            "tilts": 3,
            "inputs": {
                str(p.relative_to(Path.cwd()) if p.is_absolute() else p): digest(p) for p in paths
            },
        },
    )
    g = FixedSupport(475, 0.008, 1020, 0, 0)
    bank = np.load(POOL)
    report = {}
    for kind in ("control", "marker"):
        items = json.loads((root / (kind + ".json")).read_text())
        rows = items["rows"]
        for i, row in enumerate(rows):
            if time.process_time() - start > 58:
                raise TimeoutError()
            anchor = np.r_[bank[row["index"]], row["dx"], row["dy"]]
            scores = margins(g, anchor, float(items["target"]))
            row.update(
                order=i, scores=scores, best=max((v for v in scores if v is not None), default=None)
            )
        valid = [row for row in rows if row["best"] is not None and row["best"] > 0]
        valid.sort(key=lambda r: -r["best"])
        report[kind] = {"positive": len(valid), "checked": len(rows)}
        if kind == "control":
            report["r15_rank"] = next(i + 1 for i, r in enumerate(valid) if r["index"] == 37611)
        save(out / (kind + ".json"), items)
        print(kind, report[kind], valid[:4], flush=True)
    report.update(wall_s=time.perf_counter() - wall, cpu_s=time.process_time() - start)
    save(out / "result.json", report)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
