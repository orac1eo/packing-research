"""Fit both treatments on the same selected exchanges, including near-opposed diameters."""

import csv
import json
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
from r7_strict import constraints
from r35b.control import signature
from r45a.align45 import HERE, INPUTS, OUT, PAIRS, RUNS, manifest, references, save
from r45a.exchange45 import MODES, PILOTS, SEEDS, fingerprint, layout
from scipy.optimize import minimize
from scipy.spatial.distance import cdist

from semipack.geometry import min_enclosing_circle, pair_clearance
from semipack.model import unpack

POLISH = RUNS / "r45a_polish"
MARGIN = 1e-7
BUDGET = 110
CUTS = (0.125, 0.075, 0.19, 0.04, 0.24, 0.01, 0.0)
DIFFERENCE = 0.015


def opposed(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Find pairs whose overlapping segment has one inner endpoint from each diameter."""
    p, t, _ = unpack(x)
    n = np.column_stack([np.cos(t), np.sin(t)])
    d = p[PAIRS.j] - p[PAIRS.i]
    off = (d * n[PAIRS.i]).sum(axis=1)
    along = d[:, 1] * n[PAIRS.i, 0] - d[:, 0] * n[PAIRS.i, 1]
    mask = np.cos(t[PAIRS.i] - t[PAIRS.j]) < -0.999
    ids = np.flatnonzero(mask & (abs(off) < 0.04) & (abs(along) > 0.08) & (abs(along) < 1.91))
    return ids, np.sign(along[ids])


def smooth(x: np.ndarray, ids: np.ndarray, signs: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Replace a local clearance kink by two smooth endpoint-to-line constraints."""
    slack, jac = constraints(x, MARGIN)
    if not len(ids):
        return slack, jac
    p, theta, _ = unpack(x)
    n = np.column_stack([np.cos(theta), np.sin(theta)])
    v = np.column_stack([-n[:, 1], n[:, 0]])
    extra = np.zeros((len(ids), 46))
    rhs = np.zeros(len(ids))
    for k, (idx, s) in enumerate(zip(ids, signs, strict=True)):
        i, j = PAIRS.i[idx], PAIRS.j[idx]
        d = p[j] - p[i]
        a = d - s * v[i]
        b = d + s * v[j]
        slack[idx] = a @ n[j] - MARGIN
        rhs[k] = -b @ n[i] - MARGIN
        jac[idx] = 0.0
        jac[idx, [i, i + 15]] = -n[j]
        jac[idx, [j, j + 15]] = n[j]
        jac[idx, i + 30] = s * (n[i] @ n[j])
        jac[idx, j + 30] = a @ v[j]
        extra[k, [i, i + 15]] = n[i]
        extra[k, [j, j + 15]] = -n[i]
        extra[k, i + 30] = -b @ v[i]
        extra[k, j + 30] = s * (n[i] @ n[j])
    return np.r_[slack, rhs], np.vstack((jac, extra))


def minimize_radius(x: np.ndarray, end: float):
    ids, signs = opposed(x)
    previous, cache = None, None

    def evaluate(y):
        nonlocal previous, cache
        if time.process_time() > end:
            raise TimeoutError
        if previous is None or not np.array_equal(previous, y):
            previous, cache = y.copy(), smooth(y, ids, signs)
        return cache

    gradient = np.eye(46)[-1]
    res = minimize(
        lambda y: y[-1],
        x,
        jac=lambda y: gradient,
        constraints={
            "type": "ineq",
            "fun": lambda y: evaluate(y)[0],
            "jac": lambda y: evaluate(y)[1],
        },
        method="SLSQP",
        options={"ftol": 3e-12, "maxiter": 90},
    )
    return res, len(ids)


def queues(root: Path, states: np.ndarray) -> dict:
    with (root / "history.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert len(rows) == 2 * len(states)
    # Sample each arm at the same distance thresholds. Always fit both members of a pair.
    result = {}
    for j, mode in enumerate(MODES):
        sub = rows[j::2]
        assert all(int(r["trial"]) == i and r["mode"] == mode for i, r in enumerate(sub))
        proxy = np.array([float(r["proxy"]) for r in sub])
        assert np.array_equal(states[:, j, -1], proxy)
        dist = np.array([float(r["distance"]) for r in sub])
        order = np.argsort(proxy, kind="stable")
        for cut in CUTS:
            result[j, cut] = iter(order[dist[order] >= cut])
    return result


def select(arrays: list[np.ndarray]):
    ranked = [queues(root, a) for root, a in zip(PILOTS, arrays, strict=True)]
    seen = [set(), set()]
    # Thin almost identical penalty states, preserving independent treatment strata.
    kept = np.empty((2, 2, 80 * len(CUTS), 210))
    size = Counter()
    tested = set()
    for _ in range(80):
        for cut in CUTS:
            for j in range(2):
                for k in range(2):
                    for i in ranked[k][j, cut]:
                        if i in seen[k] or (k, j, i) in tested:
                            continue
                        tested.add((k, j, i))
                        f = fingerprint(layout(arrays[k][i, j]))
                        n = size[k, j]
                        if (cdist(f[None], kept[k, j, :n], "chebyshev") < DIFFERENCE).any():
                            continue
                        kept[k, j, n] = f
                        size[k, j] += 1
                        seen[k].add(i)
                        yield k, int(i), j, cut
                        break


def describe(result, known: set, keys: np.ndarray) -> tuple[dict, np.ndarray]:
    z = layout(result.x)
    p, t = z[:, :2], z[:, 2]
    cx, cy, radius = min_enclosing_circle(p, t)
    sig = signature(z, np.array([cx, cy]), radius)
    clearance = float(pair_clearance(p, t, PAIRS).min())
    dist = float(abs(fingerprint(z) - keys).max(axis=1).min())
    rec = {
        "radius": float(radius),
        "center": [cx, cy],
        "min_clearance": clearance,
        "distance": dist,
        "signature": sig,
        "success": bool(result.success),
        "iterations": int(result.nit),
        "different": sig[0] not in known and dist > 0.005,
    }
    return rec, z


def main(out: Path) -> None:
    paths = [p / f for p in PILOTS for f in ("states.npy", "history.tsv", "result.json")]
    manifest(
        out,
        "Free geometric SLSQP on both members of each diverse subset pair",
        "A new graph at 1e-4 tolerance remains below 2.953700061908 after all shared constraints are released.",
        "deterministic",
        [
            *INPUTS,
            *paths,
            OUT / "result.json",
            HERE / "exchange45.py",
            HERE / "polish45.py",
            Path("experiments/r7_strict.py"),
            Path("experiments/r35b/control.py"),
        ],
        budget_cpu_s=BUDGET,
        margin=MARGIN,
        thresholds=CUTS,
        duplicate_distance=DIFFERENCE,
        min_final_distance=0.005,
    )
    cpu, wall = time.process_time(), time.monotonic()
    sys.stdout = (out / "stdout.log").open("x", buffering=1)
    sys.stderr = (out / "stderr.log").open("x", buffering=1)
    refs = references()
    keys = np.array([fingerprint(z) for z in refs.values()])
    known = {
        v["signature"][0] for v in json.loads((OUT / "result.json").read_text())["inputs"].values()
    }
    arrays = [np.load(p / "states.npy") for p in PILOTS]
    count, hits = Counter(), Counter()
    best, records = {}, []
    expired = False
    with (out / "history.jsonl").open("x") as log:
        for k, i, arm, cut in select(arrays):
            if time.process_time() > cpu + BUDGET - 3:
                break
            pair = []
            for j, mode in enumerate(MODES):
                x = arrays[k][i, j]
                try:
                    result, splits = minimize_radius(x, cpu + BUDGET - 2)
                except TimeoutError:
                    expired = True
                    break
                rec, z = describe(result, known, keys)
                rec.update(
                    seed=SEEDS[k],
                    trial=i,
                    mode=mode,
                    selection=MODES[arm],
                    cutoff=cut,
                    opposed_pairs=splits,
                    proxy=float(x[-1]),
                )
                pair.append((rec, z))
            if expired:
                break
            for rec, z in pair:
                mode = rec["mode"]
                count[mode] += 1
                print(json.dumps(rec), file=log)
                records.append(rec)
                if rec["min_clearance"] <= 0 or not rec["different"]:
                    continue
                hits[mode] += 1
                key = (mode, rec["signature"][0])
                if key not in best or rec["radius"] < best[key]["radius"]:
                    best[key] = {**rec, "placements": z.tolist()}
            if len(records) % 100 == 0:
                print(
                    len(records),
                    len(best),
                    min((r["radius"] for r in best.values()), default=None),
                    time.process_time() - cpu,
                )
                log.flush()
                save(out / "survivors.json", {"fits": list(best.values())})
    save(out / "survivors.json", {"fits": list(best.values())})
    feasible = [r for r in records if r["min_clearance"] > 0]
    result = {
        "fits": count,
        "different": hits,
        "distinct_surviving_signatures": len({k[1] for k in best}),
        "paired_screens": len(records) // 2,
        "shared_cpu_cutoff": expired,
        "positive_clearance": len(feasible),
        "best_radius": min((r["radius"] for r in feasible), default=None),
        "best_different": {
            mode: min((v["radius"] for k, v in best.items() if k[0] == mode), default=None)
            for mode in MODES
        },
        "cpu_s": time.process_time() - cpu,
        "wall_s": time.monotonic() - wall,
    }
    print(result)
    save(out / "result.json", result)


if __name__ == "__main__":
    main(POLISH)
