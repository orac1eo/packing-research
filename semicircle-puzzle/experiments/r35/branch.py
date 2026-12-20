"""Relax the fixed-contact assumption using polygon inequalities and a free wall."""

import json
import time
from pathlib import Path

import numpy as np
from _ledger import now_utc
from check_isomorphism import isomorphic
from r5_area import State, write_report
from r6_area import containment_constraints
from r7_contacts import contacts
from r8_joint import read_state
from r12_search import CAP
from scipy.optimize import minimize
from stationary35 import RUNS, graph

from semipack.caps import ContactPatches
from semipack.geometry import PairTable, min_enclosing_circle
from semipack.io import sha256_file
from semipack.model import unpack
from semipack.tolerance import official_pair_areas

ALL = PairTable.upper(15)


def load(path: Path) -> State:
    if not path.name.startswith("state_"):
        return read_state(path)
    p, t, r = unpack(np.array(json.loads(path.read_text())))
    return State(np.column_stack((p, t)), np.zeros(2), r)


def descend(s: State, deadline: float) -> tuple[State, dict]:
    base = s.placements.copy()
    base[:, :2] -= s.center
    pairs = contacts(base, 0.018)
    patch = ContactPatches(base, pairs, 0.017)
    unit = 1e-3

    # Freeze only the arbitrary rotation. The center of the container is zero.
    def pose(x):
        return State(base + unit * x[:-1].reshape(-1, 3), np.zeros(2), s.radius + unit * x[-1])

    def wall(state):
        # The sign of the radial projection selects the arc. On the negative
        # side extend its constraint by the active endpoint instead.
        rho, g = containment_constraints(state, 2)
        p = state.placements
        n = np.column_stack((np.cos(p[:, 2]), np.sin(p[:, 2])))
        off = np.flatnonzero((p[:, :2] * n).sum(axis=1) < 0)
        idx = 2 * off + np.argmax(rho[:30].reshape(-1, 2)[off], axis=1)
        rho[30 + off] = rho[idx]
        g[30 + off] = g[idx]
        return rho, g[:, [*range(45), 47]]

    scale = np.maximum(
        np.linalg.norm(patch.jacobian(base, pairs, 1e-9).reshape(pairs.count, -1), axis=1), 0.003
    )
    saved = []

    def constraints(x):
        state = pose(x)
        areas = patch.areas(state.placements)
        rho, _ = wall(state)
        if (
            areas.max() < 1e-6
            and rho.max() < state.radius + 1e-11
            and (not saved or state.radius < saved[-1].radius)
        ):
            saved.append(state)
        return np.r_[(CAP - areas) / scale, state.radius - rho] / unit

    def jacobian(x):
        state = pose(x)
        _, g = wall(state)
        grad = patch.jacobian(state.placements, pairs, 1e-9).reshape(pairs.count, -1)
        return -np.vstack((np.pad(grad / scale[:, None], ((0, 0), (0, 1))), g))

    def check(x):
        if time.process_time() > deadline:
            raise TimeoutError

    bounds = [(-4, 4)] * 46
    bounds[5] = (0, 0)
    try:
        fit = minimize(
            lambda x: x[-1],
            np.zeros(46),
            jac=lambda x: np.eye(46)[-1],
            method="SLSQP",
            bounds=bounds,
            callback=check,
            constraints={"type": "ineq", "fun": constraints, "jac": jacobian},
            options={"ftol": 1e-10, "maxiter": 230},
        )
        status = str(fit.message)
    except TimeoutError:
        status = "budget"
    result = saved[-1] if saved else s
    p = result.placements
    area = official_pair_areas(p[:, :2], p[:, 2], ALL)
    x, y, r = min_enclosing_circle(p[:, :2], p[:, 2])
    return State(p, np.array([x, y]), r), {
        "status": status,
        "updates": len(saved),
        "radius": r,
        "max_area": max(area),
        "active": int(sum(area > 0)),
    }


def main():
    paths = [RUNS / f"r35a_compare/{tag}.json" for tag in "ab"]
    paths.extend(sorted((RUNS / "r4a_pool_diverse").glob("state_*.json")))
    for seed in (3501, 3502):
        files = sorted((RUNS / f"r35b_s{seed}").glob("layout_*.json"))
        starts = sorted(
            (p for p in files if json.loads(p.read_text())["min_clearance"] > -1e-5),
            key=lambda p: load(p).radius,
        )
        distinct = []
        for path in starts:
            g = graph(load(path).placements)
            if not any(isomorphic(g, h) for h in distinct):
                paths.append(path)
                distinct.append(g)
            if len(distinct) == 3:
                break
    out = RUNS / "r35c_inequalities"
    out.mkdir()
    start, cpu = time.perf_counter(), time.process_time()
    write_report(
        out / "manifest.json",
        {
            "method": "SLSQP with changing active set",
            "hypothesis": "Releasing contact equalities makes a different branch competitive.",
            "budget_cpu_s": 220,
            "started": now_utc(),
            "inputs": {str(p): sha256_file(p) for p in paths},
            "source_sha256": sha256_file(Path(__file__)),
            "cap": CAP,
        },
    )
    ref = graph(load(paths[1]).placements)
    results = []
    for i, path in enumerate(paths):
        s = load(path)
        entry = {"path": str(path), "initial": s.radius}
        t = time.process_time()
        for j in range(3):
            s, trace = descend(s, min(cpu + 218, t + 16))
            entry[str(j)] = trace
            if time.process_time() > min(cpu + 216, t + 15) or trace["status"].startswith(
                "Optimization"
            ):
                break
        entry.update(
            cpu_s=time.process_time() - t,
            same_as_reference=[
                isomorphic(graph(p.placements), ref) is not None for p in (load(path), s)
            ],
            same_graph=isomorphic(graph(load(path).placements), graph(s.placements)) is not None,
        )
        write_report(
            out / f"layout_{i}.json",
            {"placements": s.placements.tolist(), "center": s.center.tolist(), "radius": s.radius},
        )
        results.append(entry)
        print(i, entry, flush=True)
    write_report(
        out / "result.json",
        {
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.perf_counter() - start,
            "results": results,
        },
    )


if __name__ == "__main__":
    main()
