"""Run matched integer completions and score retained leaves with the pinned judge."""

import argparse
import time
from collections import Counter
from pathlib import Path

import numpy as np
from geometric import check_angles
from grid36 import BASE, BEST, LEADER, PACKED
from paired import RUNS, SOURCE, Paired, sha256_file, write_report
from pilot28 import order
from r6_area import verify
from r7_contacts import begin, checkpoint

from semipack.geometry import min_enclosing_circle
from semipack.io import write_candidate
from semipack.official import score_file


def run(seed: int, out: Path):
    cfg = {
        "seed": seed,
        "budget_s": 210,
        "radius": 0.080,
        "target": LEADER + 4e-10,
        "bank": sha256_file(SOURCE),
        "block": 24000,
        "part": seed - 3701,
        "workers": 6,
        "spread": 470,
        "limit": 120000,
        "tilts": 2,
        "reuse": 1100,
    }
    search(
        out,
        cfg,
        Paired,
        "Matched core projection",
        "Changing the shell at fixed core improves the grid.",
        [PACKED],
    )


def search(out, cfg, model, method, hypothesis, files):
    begin(
        out,
        BASE,
        cfg,
        method,
        hypothesis,
        [*files, Path("experiments/r37/paired.py"), Path("experiments/r37/pilot37.py")],
    )
    start, cpu = time.perf_counter(), time.process_time()
    pool = np.load(SOURCE)
    models = [model(k, cfg["spread"]) for k in range(2)]
    counts = [Counter(), Counter()]
    records = Counter()
    best = BEST
    near = [None, None]
    rejected = [None, None]
    indices = []
    with (out / "grid.jsonl").open("w") as log:
        for idx in order(pool, cfg["part"], cfg["workers"], cfg["block"]):
            if time.perf_counter() - start > cfg["budget_s"] - 2:
                break
            indices.append(int(idx))
            for k, g in enumerate(models):
                totals = counts[k]
                for branch, n, h, trials in g.candidates(
                    pool[idx],
                    cfg["target"],
                    cfg["radius"],
                    cfg["limit"],
                    cfg["tilts"],
                    cfg["reuse"],
                ):
                    totals.update(nodes=n, leaves=h, capped=int(n >= cfg["limit"] or h >= 512))
                    for p in trials:
                        if np.max(abs(p[:, 2])) > np.pi:
                            totals["out_of_range"] += 1
                            continue
                        q, areas, change = check_angles(p, g.model.pairs)
                        r = min_enclosing_circle(p[:, :2], p[:, 2])[2]
                        totals.update(area_pass=int(q is not None), below=int(r < LEADER))
                        info = {
                            "index": int(idx),
                            "graph": k,
                            "tilt": branch,
                            "angle8": change,
                            "mec": r,
                            "max_area": max(areas),
                            "bad": g.model.edges[areas > 1e-6].tolist(),
                        }
                        if q is not None:
                            best = checkpoint(out, q, best, records, log, info)
                        elif r < LEADER and (near[k] is None or max(areas) < near[k]["max_area"]):
                            near[k] = info
                            rejected[k] = p
            if len(indices) % 1000 == 1:
                write_report(
                    out / "progress.json",
                    {"frames": len(indices), "counts": counts, "best": best, "nearest": near},
                )
        for k, p in enumerate(rejected):
            if p is not None:
                path = out / f"rejected_{k}.json"
                near[k]["sha256"] = write_candidate(
                    path, [dict(zip(("x", "y", "theta"), v, strict=True)) for v in p]
                )
                verdict = score_file(path)
                near[k]["errors"] = verdict.errors
                if verdict.valid:
                    best = checkpoint(out, p, best, records, log, near[k])
    search = {
        "frames": len(indices),
        "counts": counts,
        "nearest": near,
        "source_official_radius": BEST,
        "best_official_radius": best,
        "search_cpu_s": time.process_time() - cpu,
        "search_wall_s": time.perf_counter() - start,
    }
    write_report(out / "search.json", search)
    write_report(out / "result.json", verify(out, search))
    print(cfg["seed"], len(indices), counts, best)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("seed", type=int, choices=range(3701, 3707))
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    run(args.seed, args.out or RUNS / f"r37b_s{args.seed}")
