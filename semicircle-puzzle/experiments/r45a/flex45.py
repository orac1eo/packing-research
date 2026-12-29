"""Trace the 28-pair fit to contact changes and release one old support at each event."""

import heapq
import json
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
from r7_strict import constraints
from r45a.align45 import HERE, INPUTS, OUT, RUNS, manifest, references, save
from r45a.exchange45 import fingerprint, layout
from r45a.grid45 import GRID, cpu, project, validate
from r45a.polish45 import POLISH, describe, minimize_radius, opposed, smooth

from semipack.model import pack, unpack

FLEX = RUNS / "r45a_flex"
BUDGET = 46
STEP = 0.025


class Chart:
    def __init__(self, z: np.ndarray, radius: float):
        self.x = pack(z[:, :2], z[:, 2], radius)
        self.ids, self.signs = opposed(self.x)
        self.gauge = np.r_[-z[:, 1], z[:, 0], np.ones(15), 0.0]
        self.gauge /= np.linalg.norm(self.gauge)

    def gaps(self, x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        return smooth(x, self.ids, self.signs)

    def slack(self, x: np.ndarray, act: np.ndarray) -> np.ndarray:
        """Skip duplicate wall rows when the farthest point is on a diameter."""
        g = self.gaps(x)[0]
        p, t, _ = unpack(x)
        inward = p[:, 0] * np.cos(t) + p[:, 1] * np.sin(t) < 0
        g[105:120][inward] = np.inf
        g[act] = np.inf
        return g

    def tangent(self, x: np.ndarray, active: np.ndarray, choose: np.ndarray) -> np.ndarray:
        jac = self.gaps(x)[1]
        system = np.vstack([jac[active], self.gauge])
        _, sigma, vt = np.linalg.svd(system)
        if sigma[-1] < 1e-9:
            raise np.linalg.LinAlgError("Rank loss")
        t = vt[-1]
        return t if choose @ t >= 0 else -t

    def correct(self, pred: np.ndarray, act: np.ndarray, row: np.ndarray | int) -> np.ndarray:
        """Intersect the contact branch with a transverse plane or a new contact."""
        y = pred.copy()
        for _ in range(9):
            g, jac = self.gaps(y)
            if isinstance(row, int):
                res, grad = g[row], jac[row]
            else:
                res, grad = row @ (y - pred), row
            rhs = np.r_[g[act], self.gauge @ (y - self.x), res]
            if abs(rhs).max() < 2e-10:
                return y
            delta = np.linalg.solve(np.vstack((jac[act], self.gauge, grad)), rhs)
            if abs(delta).max() > 0.12:
                break
            y -= delta
        raise np.linalg.LinAlgError("Correction failed")

    def walk(self, origin: np.ndarray, active: np.ndarray, orient: np.ndarray, end: float):
        x = best = origin
        length, dt = 0.0, STEP
        hit = None
        samples = []
        status = "length"
        for _ in range(120):
            if cpu() > end:
                status = "budget"
                break
            try:
                t = self.tangent(x, active, orient)
                y = self.correct(x + dt * t, active, t)
                slack = self.slack(y, active)
                crossed = np.flatnonzero(slack < -1e-8)
                if crossed.size:
                    old = self.slack(x, active)[crossed]
                    fraction = np.clip(old / (old - slack[crossed]), 0.0, 1.0)
                    k = int(fraction.argmin())
                    row = int(crossed[k])
                    trial = self.correct(x + fraction[k] * (y - x), active, row)
                    if self.slack(trial, active).min() < -1e-8:
                        raise np.linalg.LinAlgError("Competing contacts")
                    y, hit = trial, row
            except np.linalg.LinAlgError:
                if dt > 0.0004:
                    dt *= 0.5
                    continue
                status = "correction"
                break
            if constraints(y, 0.0)[0].min() < -1e-8:
                hit = None
                status = "geometric_violation"
                break
            length += float(np.linalg.norm(y - x))
            x, orient = y, t
            samples.append([length, float(y[-1])])
            if x[-1] < best[-1]:
                best = x
            if hit is not None:
                status = "contact"
                break
            if x[-1] > 3.04:
                status = "radius"
                break
            if length >= 1.2:
                break
        return x, best, {"status": status, "hit": hit, "samples": samples, "length": length}


def main() -> None:
    paths = [
        GRID / "result.json",
        POLISH / "survivors.json",
        OUT / "result.json",
        *INPUTS,
        HERE / "flex45.py",
        HERE / "exchange45.py",
        HERE / "polish45.py",
        HERE / "grid45.py",
        Path("experiments/r7_strict.py"),
        Path("experiments/r35b/control.py"),
    ]
    manifest(
        FLEX,
        "Predictor-corrector continuation with active-set changes on the 28-pair exchange",
        "Leaving a shared diameter support at the next contact accesses a smaller distinct geometry.",
        "deterministic",
        paths,
        budget_cpu_s=BUDGET,
        max_depth=6,
        step=STEP,
        minimum_radius_gain=1e-6,
        max_branch_length=1.2,
        max_radius=3.04,
    )
    start, wall = cpu(), time.monotonic()
    sys.stdout = (FLEX / "stdout.log").open("x", buffering=1)
    sys.stderr = (FLEX / "stderr.log").open("x", buffering=1)
    base = json.loads(paths[0].read_text())["checks"]["fixed"]
    rec = min(
        (r for r in json.loads(paths[1].read_text())["fits"] if r["mode"] == "fixed"),
        key=lambda r: r["radius"],
    )
    z = np.array(rec["placements"])
    z[:, :2] -= np.array(rec["center"])
    chart = Chart(z, rec["radius"])
    active = np.array(base["strict_fit_support"]["active_indices"])
    assert len(active) == 44 and abs(chart.gaps(chart.x)[0][active]).max() < 1e-8
    best = chart.x
    count, queue, visited, roots = Counter(), [], set(), []
    visits = 0
    for sign in (-1, 1):
        heapq.heappush(queue, (0, 0, sign, -1, chart.x, active, np.eye(46)[0] * sign))
    ticket = 2
    with (FLEX / "paths.jsonl").open("x") as f:
        while queue and cpu() < start + BUDGET - 12:
            depth, _, key, released, x, act, orient = heapq.heappop(queue)
            y, low, info = chart.walk(x, act, orient, start + BUDGET - 12)
            visits += 1
            count[info["status"]] += 1
            if low[-1] < best[-1]:
                best = low
            entry = {
                "key": key,
                "depth": depth,
                "released": released,
                "active": act.tolist(),
                "start_radius": x[-1],
                "end_radius": y[-1],
                "minimum": low[-1],
                **info,
            }
            print(json.dumps(entry), file=f)
            if depth == 0:
                roots.append({**entry, "endpoint": y.tolist()})
                print(key, info["hit"], info["length"], y[-1])
            if info["hit"] is None or info["length"] < 1e-5 or depth >= 6:
                continue
            event = np.sort(np.r_[act, info["hit"]])
            loc = (tuple(event), tuple(np.round(y, 5)))
            if loc in visited:
                continue
            visited.add(loc)
            jac = chart.gaps(y)[1]
            for r in act:
                new = event[event != r]
                if len(new) != 44:
                    continue
                priority = 0 if r in chart.ids or r >= 150 else 1
                heapq.heappush(
                    queue,
                    (depth + 1, priority + y[-1], ticket, int(r), y, new, jac[r]),
                )
                ticket += 1
    result = {
        "roots": roots,
        "visited_branches": visits,
        "unique_events": len(visited),
        "status": count,
        "pending": len(queue),
        "best_radius": float(best[-1]),
        "initial_radius": float(chart.x[-1]),
    }
    if best[-1] < chart.x[-1] - 1e-6:
        result["candidate_state"] = layout(best).tolist()
        known = {d["signature"][0] for d in json.loads(paths[2].read_text())["inputs"].values()}
        keys = np.array([fingerprint(p) for p in references().values()])
        try:
            fit, _ = minimize_radius(best, time.process_time() + 2.5)
            row, z = describe(fit, known, keys)
            result["fit"] = row
            if row["different"] and row["min_clearance"] > 0:
                grid, _ = project(z, z, start + BUDGET - 6)
                result["print"] = validate(FLEX, "distinct", grid)
        except TimeoutError:
            result["fit"] = "timeout"
    result.update(cpu_s=cpu() - start, wall_s=time.monotonic() - wall)
    save(FLEX / "result.json", result)
    print(visits, count, result["best_radius"], result["cpu_s"])


if __name__ == "__main__":
    main()
