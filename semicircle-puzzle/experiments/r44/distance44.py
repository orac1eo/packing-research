"""Test whether stronger diversity filtering prevents return to the old graphs."""

import csv
import json
import time

import numpy as np
from _ledger import now_utc
from actions44 import HERE, gaps
from branch import State, descend
from joint44 import REFS, RUNS, distance, fingerprint, load, poses
from r6_area import write_report
from r7_strict import polish
from r35b.control import signature
from refit44 import distinct_masks, layout

from semipack.fast import soft_relax_c
from semipack.geometry import min_enclosing_circle
from semipack.io import sha256_file
from semipack.model import pack

OUT = RUNS / "r44d_distance"
CONTROL = RUNS / "r44a_refit"
SEEDS = (4401, 4402)


def select(rows, seed: int, count: int) -> list[dict]:
    eligible = [
        row
        for row in rows
        if int(row["seed"]) == seed and int(row["labels"]) == 4 and float(row["distance"]) > 0.13
    ]
    return sorted(eligible, key=lambda row: float(row["proxy"]))[:count]


def main():
    paths = {s: RUNS / f"r44a_s{s}/actions4.npy" for s in SEEDS}
    OUT.mkdir()
    files = [
        *REFS,
        *paths.values(),
        CONTROL / "relaxed.tsv",
        CONTROL / "result.json",
        HERE / "distance44.py",
        HERE / "joint44.py",
        HERE / "refit44.py",
        HERE / "actions44.py",
        HERE.parent / "r35/branch.py",
        HERE.parent / "r7_strict.py",
        HERE.parent / "r35b/control.py",
    ]
    write_report(
        OUT / "manifest.json",
        {
            "method": "Matched numbers of two-axis fits with a larger minimum distance",
            "hypothesis": "Requiring distance above 0.13 after penalty relaxation preserves a different graph after polishing.",
            "seed": "deterministic",
            "budget_cpu_s": 136,
            "created_utc": now_utc(),
            "sources": {str(p): sha256_file(p) for p in files},
        },
    )
    start, cpu = time.monotonic(), time.process_time()
    with (CONTROL / "relaxed.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    previous = json.loads((CONTROL / "result.json").read_text())["fits"]
    features = np.array([fingerprint(load(p)) for p in REFS])
    candidates = []
    for s, path in paths.items():
        z = load(REFS[s - 4401])
        masks = {int(row[3]): row for row in distinct_masks(path)}
        control = [r for r in previous if r["labels"] == 4 and r["seed"] == s]
        for row in select(rows, s, len(control)):
            if time.process_time() - cpu > 88:
                break
            code = int(row["code"])
            _, p = poses(masks[code], z)
            x, _ = soft_relax_c(pack(p[:, :2], p[:, 2], 2.95), (2.0, 20.0, 200.0, 2000.0), 110, 0.0)
            assert abs(x[-1] - float(row["proxy"])) < 1e-10
            fit = polish(x, 1e-7, np.inf)
            q = layout(fit.x)
            cx, cy, r = min_enclosing_circle(q[:, :2], q[:, 2])
            center = np.array([cx, cy])
            sig = signature(q, center, r)
            record = {
                "seed": s,
                "code": code,
                "before": float(row["distance"]),
                "after": distance(q, features),
                "radius": r,
                "min_gap": float(min(gaps(q))),
                "signature": sig,
                "success": bool(fit.success),
                "center": center.tolist(),
                "placements": q.tolist(),
            }
            candidates.append(record)
            print(s, code, r, record["min_gap"], sig, flush=True)
    feasible = [rec for rec in candidates if rec["min_gap"] > 0 and rec["after"] > 0.035]
    result = {"fits": candidates, "eligible": len(feasible)}
    if feasible and time.process_time() - cpu < 100:
        best = min(feasible, key=lambda r: r["radius"])
        state = State(np.array(best["placements"]), np.array(best["center"]), best["radius"])
        updated, info = descend(state, cpu + 129)
        result["polygon"] = {
            **info,
            "seed": best["seed"],
            "code": best["code"],
            "placements": updated.placements.tolist(),
        }
    result.update(cpu_s=time.process_time() - cpu, wall_s=time.monotonic() - start)
    write_report(OUT / "result.json", result)
    print(result["eligible"], result["cpu_s"], flush=True)


if __name__ == "__main__":
    main()
