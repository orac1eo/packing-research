"""Fit normalized contact inequalities at a rejected file, in grid units."""

from __future__ import annotations

import argparse
import json
import time
from dataclasses import dataclass
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from _ledger import now_utc
from r5_area import State, write_report
from r8_joint import walls
from r12_search import dual_bounds, make_model
from r13c_stress import polygon_gradients
from scipy.optimize import linprog

from semipack.caps import ContactPatches
from semipack.geometry import min_enclosing_circle
from semipack.io import sha256_file

ROOT = Path("experiments/runs")
BASE = Path("solutions/round15_official.json")
TARGET = 2.9485269238856113
BEST = 2.948526931599013
FRAMES = (172, 229, 345)
PATCH = (7, 10, 12, 13, 14)
INCIDENT = tuple(sorted((*PATCH, 0, 3, 4, 6)))
ALL = tuple(range(15))
SUPPORT = (2, 5, 11)


def source(frame: int) -> Path:
    return ROOT / "r24d_rejections" / f"rejected_{frame}_0_0.json"


def read(path: Path) -> np.ndarray:
    return np.array([[p[k] for k in ("x", "y", "theta")] for p in json.loads(path.read_bytes())])


@dataclass
class ContactSystem:
    p: np.ndarray
    pairs: object
    edges: np.ndarray
    A: np.ndarray
    b: np.ndarray
    dual: np.ndarray
    area: np.ndarray
    radius: float

    def inequalities(self, target: float):
        # Cancel the unknown disk center using all positive wall triples.
        h = self.b.copy()
        h[30:] += (target - self.radius) * 1e6
        return np.vstack((self.A[:30], self.dual @ self.A[30:])), np.r_[h[:30], self.dual @ h[30:]]


def contact_system(p: np.ndarray) -> ContactSystem:
    reference = make_model()
    x, y, r = min_enclosing_circle(p[:, :2], p[:, 2])
    state = State(p, np.array([x, y]), r)
    rho, wall = walls(state)
    assert wall.shape == (11, 48)
    dual = dual_bounds(SimpleNamespace(wall_grad=wall[:, 45:47]))
    areas = ContactPatches(p, reference.pairs, 1e-7).areas(p)
    grad = polygon_gradients(p, reference.edges)
    scale = np.linalg.norm(grad[np.arange(30), reference.edges[:, 0], :2], axis=1)
    A = np.vstack((grad.reshape(30, 45) / scale[:, None], wall[:, :45]))
    b = np.r_[(1e-6 - areas) * 1e6 / scale, (r - rho) * 1e6]
    return ContactSystem(p, reference.pairs, reference.edges, A, b, dual, areas, r)


def columns(bodies, anchors):
    return np.array(
        [k for k in range(45) if k // 3 in bodies and (k % 3 == 2 or k // 3 not in anchors)]
    )


def soften(g: ContactSystem, bodies, anchors, target, width, integer, limit):
    A, b = g.inequalities(target)
    ids = columns(bodies, anchors)
    rows = np.column_stack((A[:, ids], -np.r_[np.ones(30), np.zeros(len(b) - 30)]))
    result = linprog(
        np.eye(len(ids) + 1)[-1],
        rows,
        b,
        bounds=[(-width, width)] * len(ids) + [(0, None)],
        integrality=np.r_[np.full(len(ids), integer), False],
        options={"time_limit": limit, "mip_rel_gap": 0.0},
    )
    if result.status not in (0, 1, 2):
        raise ValueError(result.message)
    report = {
        "status": ("optimal", "timeout", "infeasible")[result.status],
        "cost": result.fun,
        "bound": result.fun if result.success else result.get("mip_dual_bound"),
    }
    if result.x is not None:
        change = np.zeros(45)
        change[ids] = result.x[:-1]
        report.update(max_step=float(abs(change).max()), delta=change.tolist())
    return report


def main(out: Path):
    out.mkdir()
    groups = {
        "patch": (PATCH, SUPPORT),
        "incident": (INCIDENT, SUPPORT),
        "support": (ALL, SUPPORT),
        "free": (ALL, (1,)),
    }
    files = [
        BASE,
        *map(source, FRAMES),
        Path("experiments/r25/conflicts.py"),
        Path("experiments/r13c_stress.py"),
    ]
    write_report(
        out / "manifest.json",
        {
            "created_utc": now_utc(),
            "seed": "deterministic",
            "threads": 1,
            "budget_cpu_s": 200,
            "hypothesis": "Local and extended contact groups have different integer repair costs",
            "target": TARGET,
            "incumbent": BEST,
            "groups": groups,
            "limits_s": 4,
            "widths": [8, 512],
            "sources": {str(p): sha256_file(p) for p in files},
        },
    )
    start, cpu = time.perf_counter(), time.process_time()
    control = soften(contact_system(read(BASE)), ALL, SUPPORT, BEST + 1e-12, 0, True, 4)
    assert control["cost"] is not None and control["cost"] < 1e-8
    systems = {j: contact_system(read(source(j))) for j in FRAMES}
    report = {"control": control, "cases": []}
    for width, target in ((8, TARGET), (512, TARGET), (512, BEST)):
        for name, (bodies, anchors) in groups.items():
            for j, g in systems.items():
                if time.process_time() - cpu > 190:
                    break
                cont = soften(g, bodies, anchors, target, width, False, 4)
                mip = soften(g, bodies, anchors, target, width, True, 4)
                item = {
                    "frame": j,
                    "group": name,
                    "width": width,
                    "target": target,
                    "lp": cont,
                    "mip": mip,
                }
                print(
                    j,
                    name,
                    width,
                    cont["cost"],
                    mip["status"],
                    mip["cost"],
                    mip["bound"],
                    flush=True,
                )
                report["cases"].append(item)
                report.update(wall_s=time.perf_counter() - start, cpu_s=time.process_time() - cpu)
                write_report(out / "result.json", report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    main(parser.parse_args().out)
