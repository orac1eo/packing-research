"""Refit matched releases with free poses and check the strongest non-parent grid per arm."""

import csv
import json
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
from r35b.control import signature
from r45a.align45 import RUNS, manifest, save
from r45a.exchange45 import fingerprint, layout
from r45a.grid45 import cpu, project, support, validate
from r45a.polish45 import POLISH, describe, minimize_radius
from r46a.align46 import FILES, HERE, PILOTS, SEEDS, SOURCE, sources
from r46a.exchange46 import MODES
from scipy.spatial.distance import cdist

from semipack.geometry import containment

CHECK = RUNS / "r46a_check"
BUDGET = 260
CUTS = (0.12, 0.22, 0.07, 0.17, 0.035, 0.0)
GOAL = 2.949180774624


def selection(arrays: list[np.ndarray], keys: np.ndarray):
    """Visit both sides of a pair whenever either one merits a fit."""
    queues = {}
    tested, chosen = set(), set()
    kept = np.empty((2, 2, 384, 210))
    size = Counter()
    for k, array in enumerate(arrays):
        for j in range(2):
            order = np.argsort(array[:, j, -1], kind="stable")
            features = np.array([fingerprint(layout(x)) for x in array[:, j]])
            dist = cdist(features, keys, "chebyshev").min(axis=1)
            for cut in CUTS:
                queues[k, j, cut] = iter(order[dist[order] >= cut])
    for _ in range(64):
        for cut in CUTS:
            for j in (1, 0):
                for k in range(2):
                    for i in queues[k, j, cut]:
                        if (k, i) in chosen or (k, i, j) in tested:
                            continue
                        tested.add((k, i, j))
                        f = fingerprint(layout(arrays[k][i, j]))
                        n = size[k, j]
                        if (cdist(f[None], kept[k, j, :n], "chebyshev") < 0.018).any():
                            continue
                        chosen.add((k, i))
                        kept[k, j, n] = f
                        size[k, j] += 1
                        yield k, int(i), j, cut
                        break


def pilot_counts(root: Path) -> dict:
    """Repeated donor masks receive the same initial condition for each alignment."""
    with (root / "history.tsv").open() as f:
        history = list(csv.DictReader(f, delimiter="\t"))
    result = {}
    for mode in MODES:
        rows = [r for r in history if r["mode"] == mode]
        keys = {(r["fit"], r["mask"], r["fraction"]) for r in rows}
        result[mode] = {
            "starts": len(rows),
            "distinct_descriptors": len(keys),
            "initially_open": Counter(r["initially_open"] for r in rows),
            "projected_open": Counter(r["projected_open"] for r in rows),
            "close_to_30_pair_parent": sum(
                r["nearest"] in ("a", "b") and float(r["distance"]) < 0.02 for r in rows
            ),
        }
    return result


def register(out: Path) -> None:
    manifest(
        out,
        "Paired free geometric fits, polygon optimization and signed grid checks",
        "A previously distinct non-parent family reaches within 0.0005 of the strict radius after collective releases.",
        "4601,4602",
        [
            *FILES,
            *[p / file for p in PILOTS for file in ("states.npy", "history.tsv", "result.json")],
            HERE / "align46.py",
            HERE / "exchange46.py",
            HERE / "refit46.py",
            SOURCE / "exchange45.py",
            SOURCE / "polish45.py",
            SOURCE / "grid45.py",
            Path("experiments/r35b/control.py"),
            Path("experiments/r35/branch.py"),
            Path("experiments/r7_strict.py"),
            Path("experiments/r7_contacts.py"),
            Path("experiments/r6_area.py"),
            Path("experiments/r12_search.py"),
        ],
        budget_cpu_s=BUDGET,
        fit_cpu_s=162,
        fit_wall_guard_s=178,
        goal=GOAL,
        duplicate_distance=0.018,
        thresholds=CUTS,
        comparison="Near-pair signatures at 1e-4 and sorted-distance change above 0.005",
    )


def fit_pool(out: Path, start: float, wall: float) -> tuple[dict, list]:
    base, donors, _ = sources()
    refs = [base, *donors.values()]
    keys = np.array([fingerprint(z) for z in refs])
    known = set()
    for z in refs:
        radius = float(containment(z[:, :2], z[:, 2], np.zeros(2)).max())
        known.add(signature(z, np.zeros(2), radius)[0])
    previous = {
        r["signature"][0] for r in json.loads((POLISH / "survivors.json").read_text())["fits"]
    }
    arrays = [np.load(p / "states.npy") for p in PILOTS]
    history = []
    for k, root in enumerate(PILOTS):
        with (root / "history.tsv").open() as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        assert len(rows) == 2 * len(arrays[k])
        for j, r in enumerate(rows):
            assert int(r["trial"]) == j // 2 and r["mode"] == MODES[j % 2]
            assert float(r["proxy"]) == arrays[k][j // 2, j % 2, -1]
        history.append(rows)
    best, records = {}, []
    with (out / "fits.jsonl").open("x") as log:
        for k, i, selected, cutoff in selection(arrays, keys):
            if cpu() - start > 161 or time.monotonic() - wall > 178:
                break
            pair = []
            for j, mode in enumerate(MODES):
                x = arrays[k][i, j]
                try:
                    fit, splits = minimize_radius(x, time.process_time() + 162 - (cpu() - start))
                except TimeoutError:
                    return best, records
                rec, z = describe(fit, known, keys)
                r = history[k][2 * i + j]
                rec.update(
                    seed=SEEDS[k],
                    trial=i,
                    mode=mode,
                    selection=MODES[selected],
                    cutoff=cutoff,
                    alignment=int(r["fit"]),
                    mask=int(r["mask"]),
                    fraction=float(r["fraction"]),
                    prior_survivor=rec["signature"][0] in previous,
                    opposed_splits=splits,
                )
                pair.append((rec, z))
            for rec, z in pair:
                print(json.dumps(rec), file=log)
                records.append(rec)
                if rec["min_clearance"] > 0 and rec["different"]:
                    key = (rec["mode"], rec["signature"][0])
                    if key not in best or rec["radius"] < best[key]["radius"]:
                        best[key] = {**rec, "placements": z.tolist()}
            if len(records) % 40 == 0:
                log.flush()
                save(out / "survivors.json", {"fits": list(best.values())})
                radius = min((r["radius"] for r in best.values()), default=None)
                print(len(records), len(best), radius, cpu() - start, time.monotonic() - wall)
    return best, records


def check(out: Path, rec: dict, end: float) -> dict:
    from branch import State, descend

    base = np.array(rec["placements"])
    base[:, :2] -= np.array(rec["center"])
    state = State(base, np.zeros(2), rec["radius"])
    goal, info = descend(state, time.process_time() + max(0.1, min(25, end - cpu() - 15)))
    z = goal.placements.copy()
    z[:, :2] -= goal.center
    try:
        rows, screen = project(base, z, end - 9)
    except RuntimeError:
        rows, screen = project(base, base, end - 9)
        screen["fallback"] = "strict geometry"
    mode = rec["mode"]
    validated = validate(out, mode, rows)
    try:
        local = support(base, rec["radius"])
    except RuntimeError as exc:
        local = {"error": str(exc)}
    return {
        "source": {k: v for k, v in rec.items() if k != "placements"},
        "linear": local,
        "polygon": {**info, "placements": z.tolist()},
        "screen": screen,
        **validated,
    }


def main() -> None:
    register(CHECK)
    sys.stdout = (CHECK / "stdout.log").open("x", buffering=1)
    sys.stderr = (CHECK / "stderr.log").open("x", buffering=1)
    start, wall = cpu(), time.monotonic()
    best, records = fit_pool(CHECK, start, wall)
    save(CHECK / "survivors.json", {"fits": list(best.values())})
    fit_cpu, fit_wall = cpu() - start, time.monotonic() - wall
    chosen, stats, checks = [], {}, {}
    for mode in MODES:
        rows = [r for r in records if r["mode"] == mode]
        pos = [r for r in rows if r["min_clearance"] > 0]
        candidates = [r for (m, _), r in best.items() if m == mode]
        stats[mode] = {
            "attempts": len(rows),
            "positive": len(pos),
            "different": sum(r["different"] for r in pos),
            "signatures": len(candidates),
            "absent_from_round45": sum(not r["prior_survivor"] for r in candidates),
            "best_any": min((r["radius"] for r in pos), default=None),
            "best_different": min((r["radius"] for r in candidates), default=None),
            "within_goal": sum(r["radius"] < GOAL for r in candidates),
        }
        if candidates:
            chosen.append(min(candidates, key=lambda r: r["radius"]))
    print(stats)
    for rec in sorted(chosen, key=lambda r: r["radius"]):
        mode = rec["mode"]
        checks[mode] = check(CHECK, rec, min(start + BUDGET - 1, cpu() + 46))
        print(mode, checks[mode]["official"])
        save(CHECK / "checks.json", checks)
    valid = [r for r in checks.values() if r["official"]["valid"]]
    top = min(valid, key=lambda r: r["official"]["score"]) if valid else None
    result = {
        "stats": stats,
        "pilots": {p.name: pilot_counts(p) for p in PILOTS},
        "fit_cpu_s": fit_cpu,
        "fit_wall_s": fit_wall,
        "checks": checks,
        "best_official_radius": top["official"]["score"] if top else None,
        "candidate_sha256": top["sha256"] if top else None,
        "strict_shape_status": top["strict_shape_status"] if top else None,
        "cpu_s": cpu() - start,
        "wall_s": time.monotonic() - wall,
    }
    save(CHECK / "result.json", result)


if __name__ == "__main__":
    main()
