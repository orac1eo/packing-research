"""Local optimization on a fixed family of active contacts."""

from __future__ import annotations

import json
import time
from pathlib import Path

from r5_area import State, record, write_report
from r6_area import containment_constraints
from r7_contacts import contacts

# isort: split
import numpy as np
import shapely
from scipy.optimize import minimize

from semipack.caps import ContactPatches
from semipack.geometry import PairTable

MICRO = 1e-6


def read_state(path: Path) -> State:
    data = json.loads(path.read_text())
    return State(np.array(data["placements"]), np.array(data["center"]), data["radius"])


def dense_areas(rows: np.ndarray, pairs: PairTable, resolution: int = 32769) -> np.ndarray:
    """Estimate true overlap for pair-specific guard bands with finer arcs."""
    t = rows[:, 2, None] + np.linspace(-np.pi / 2, np.pi / 2, resolution)
    vertices = np.stack((np.cos(t), np.sin(t)), axis=2) + rows[:, None, :2]
    polygons = shapely.polygons(vertices)
    return shapely.area(shapely.intersection(polygons[pairs.i], polygons[pairs.j]))


def guard_bands(rows, pairs, slack):
    coarse = ContactPatches(rows, pairs, 1e-7).areas(rows)
    return (1 - slack) * MICRO - np.maximum(0, dense_areas(rows, pairs) - coarse)


def walls(state: State):
    rho, gradient = containment_constraints(state, 1e-5)
    active = rho > state.radius - 0.01
    return rho[active], gradient[active]


def refine(state: State, pairs: PairTable, caps: np.ndarray, deadline: float, log) -> State:
    """Follow contact equalities while allowing the four residual degrees of freedom."""
    patch = ContactPatches(state.placements, pairs, 0.0001)
    base = np.r_[state.placements.ravel(), state.center, state.radius]
    scale = np.linalg.norm(
        patch.jacobian(state.placements, pairs, 1e-9).reshape(pairs.count, -1), axis=1
    )

    # Keep the first pose fixed and measure displacements in microunits.
    def pose(x):
        v = base.copy()
        v[3:] += MICRO * x
        return State(v[:-3].reshape(-1, 3), v[-3:-1], v[-1])

    def constraint(x):
        s = pose(x)
        rho, _ = walls(s)
        patch = ContactPatches(s.placements, pairs, 1e-7)
        return np.r_[(patch.areas(s.placements) - caps) / scale, rho - s.radius] / MICRO

    def jacobian(x):
        s = pose(x)
        _, j = walls(s)
        patch = ContactPatches(s.placements, pairs, 1e-7)
        g = patch.jacobian(s.placements, pairs, 1e-9).reshape(len(scale), -1)
        return np.vstack((np.pad(g / scale[:, None], ((0, 0), (0, 3))), j))[:, 3:]

    saved = []

    def trace(x):
        err = float(np.max(np.abs(constraint(x))))
        record(log, {"radius": float(pose(x).radius), "max_residual_micro": err})
        if err < 1e-4:
            saved.append(pose(x))
        if time.perf_counter() > deadline:
            raise TimeoutError

    objective = np.zeros(len(base) - 3)
    objective[-1] = 1.0
    try:
        fit = minimize(
            lambda x: x[-1],
            np.zeros_like(objective),
            jac=lambda x: objective,
            constraints={"type": "eq", "fun": constraint, "jac": jacobian},
            method="SLSQP",
            bounds=[(-2500, 2500)] * len(objective),
            callback=trace,
            options={"ftol": 1e-8, "maxiter": 130},
        )
        record(
            log, {"status": str(fit.message), "iterations": fit.nit, "radius": pose(fit.x).radius}
        )
        return min(saved, key=lambda s: s.radius) if saved else pose(fit.x)
    except TimeoutError:
        record(log, {"status": "continuous deadline"})
        return min(saved, key=lambda s: s.radius) if saved else state


def continuous(initial: Path, out: Path, config: dict, deadline: float):
    state = read_state(initial)
    pairs = contacts(state.placements, 0.0001)
    with (out / "joint.jsonl").open("w") as log:
        for step in range(2):
            caps = guard_bands(state.placements, pairs, config["slack"])
            state = refine(state, pairs, caps, deadline, log)
            write_report(
                out / f"joint_{step}.json",
                {
                    "radius": float(state.radius),
                    "center": state.center.tolist(),
                    "placements": state.placements.tolist(),
                    "caps": caps.tolist(),
                    "dense": dense_areas(state.placements, pairs).tolist(),
                },
            )
            if time.perf_counter() >= deadline:
                break
    return state, pairs
