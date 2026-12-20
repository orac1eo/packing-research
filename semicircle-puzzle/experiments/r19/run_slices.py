"""Search the three least costly twist choices for each profiled orientation."""

import argparse
import json
import time
from collections import Counter
from itertools import islice
from pathlib import Path

from pilot import (
    BASE,
    MODES,
    THREAD_ENV,
    begin,
    checkpoint,
    score_file,
    sha256_file,
    verify,
    write_report,
)
from search import INITIAL, POOL
from slices import Slices, np

from semipack.caps import ContactPatches
from semipack.geometry import min_enclosing_circle
from semipack.io import round_placements, serialize

ROOT = Path("experiments/runs")
EXTRA = ROOT / "r19c_bank/pool.npy"


def order(pool, part, workers):
    for start in range(0, len(pool), 8000):
        block = np.arange(start, min(len(pool), start + 8000))
        yield from block[np.argsort(pool[block, 0])][part::workers]


def run(out, cfg, best, solver=Slices):
    start, cpu = time.perf_counter(), time.process_time()
    model = solver(*cfg["settings"])
    pool = np.load(cfg["pool"])
    count = Counter()
    with (out / "grid.jsonl").open("w") as log:
        for idx in islice(order(pool, cfg["part"], cfg["workers"]), cfg.get("skip", 0), None):
            if time.perf_counter() - start >= cfg["budget_s"] - 0.5:
                break
            target = (best - model.model.state.radius) * 1e6 + 0.0004
            count["frames"] += 1
            for branch, n, raw, trials in model.candidates(pool[idx], target, **cfg["kernel"]):
                if model.last[0] == pool[idx, 0]:
                    basis = int(idx)
                count.update(
                    nodes=n,
                    raw=raw,
                    screened=len(trials),
                    limited=int(n >= cfg["kernel"]["limit"] or raw == 512),
                )
                for trial in trials:
                    if np.max(abs(trial[:, 2])) > np.pi:
                        count["angles"] += 1
                        continue
                    r = min_enclosing_circle(trial[:, :2], trial[:, 2])[2]
                    if r >= best - 1e-12:
                        count["radius"] += 1
                        continue
                    patches = ContactPatches(trial, model.model.pairs, 1e-7)
                    area = patches.areas(trial)
                    if max(area) > 1e-6:
                        count["area"] += 1
                        count[f"worst_{np.argmax(area)}"] += 1
                        continue
                    details = {
                        "anchor": int(idx),
                        "basis": basis,
                        "branch": branch,
                        "target": target,
                        "mec_estimate": r,
                        "max_area": float(max(area)),
                    }
                    best = checkpoint(out, trial, best, count, log, details)
                    print(out.name, best, idx, flush=True)
            if count["frames"] % 500 == 1:
                write_report(
                    out / "progress.json",
                    {"counts": count, "best": best, "wall_s": time.perf_counter() - start},
                )
    if hasattr(model, "diagnostics"):
        write_report(out / "diagnostics.json", model.diagnostics())
    return {
        "best_official_radius": best,
        "counts": count,
        "search_wall_s": time.perf_counter() - start,
        "search_cpu_s": time.process_time() - cpu,
    }


def replay(out, solver=Slices):
    cfg = json.loads((out / "manifest.json").read_text())["config"]
    assert sha256_file(Path(cfg["pool"])) == cfg["pool_sha256"]
    model = solver(*cfg["settings"])
    pool = np.load(cfg["pool"])
    retained = BASE
    for line in (out / "grid.jsonl").read_text().splitlines():
        rec = json.loads(line)
        model.last = None
        for index in (rec["basis"], rec["anchor"]):
            result = list(model.candidates(pool[index], rec["target"], **cfg["kernel"]))
        trials = result[rec["branch"]][-1]
        path = out / "incumbents" / rec["file"]

        def matches(p, path=path):
            rows = [dict(zip(("x", "y", "theta"), map(float, r), strict=True)) for r in p]
            return serialize(round_placements(rows)) == path.read_text()

        if sha256_file(path) != rec["sha256"] or not any(map(matches, trials)):
            raise ValueError("Could not replay slice")
        if rec["valid"] and rec["score"] < score_file(retained).score:
            retained = path
    assert retained.read_bytes() == (out / "candidate.json").read_bytes()
    print("Verified", out, sha256_file(retained))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=int, choices=(1901, 1902, 1903, 1904, 1911, 1912))
    parser.add_argument("--run-id")
    parser.add_argument("--replay", action="store_true")
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args()
    extra = args.seed > 1910
    arm = "c" if extra else "b"
    out = ROOT / (args.run_id or f"r19{arm}_s{args.seed}")
    if args.replay:
        replay(out)
        return
    pool = EXTRA if extra else POOL
    cfg = {
        "seed": args.seed,
        "part": args.seed % 10 - 1,
        "workers": 2 if extra else 4,
        "budget_s": 420,
        "threads": THREAD_ENV,
        "settings": [360, 0.007, 730] if extra else [455, 0.008, 950],
        "kernel": {"radius": 0.063 if extra else 0.0775, "limit": 90000, "count": 3, "reuse": 430},
        "pool": str(pool),
        "pool_sha256": sha256_file(pool),
        "modes_sha256": sha256_file(MODES),
        "initial_sha256": sha256_file(INITIAL),
    }
    if args.resume:
        if not extra or args.run_id or (out / "grid.jsonl").read_text():
            raise ValueError("Resume only an interrupted C run without new incumbents")
        cfg["skip"] = json.loads((out / "progress.json").read_bytes())["counts"]["frames"]
        cfg["budget_s"] = 185
        cfg["parent"] = str(out)
        out = ROOT / (out.name + "_resume")
    files = [
        Path("experiments") / n
        for n in (
            "r19/slices.py",
            "r19/run_slices.py",
            "r17b/project.py",
            "r17b/branch.cpp",
            "r17b/curvature.py",
            "r15/search.py",
            "r14b/pose.py",
            "r12_search.py",
            "r13c_stress.py",
            "r7_contacts.py",
            "r6_area.py",
        )
    ]
    begin(
        out,
        BASE,
        cfg,
        "Fixed twist and quadratic screening",
        "New frames improve the grid"
        if extra
        else "Separate signed tilt choices recover an improvement",
        files,
    )
    best = score_file(BASE).score
    report = run(out, cfg, best) | {"source_official_radius": best}
    write_report(out / "search.json", report)
    write_report(out / "result.json", verify(out, report))
    print(out.name, report, flush=True)


if __name__ == "__main__":
    main()
