"""Test the second discrete five-center choice at fixed rotation."""

import argparse
import time
from collections import Counter
from pathlib import Path

from alternate import OUT
from pilot import BASE, MODES, Profile, np, reconstruct, score_file, sha256_file
from r5_area import THREAD_ENV, write_report
from r6_area import verify
from r7_contacts import begin, checkpoint

from semipack.caps import ContactPatches
from semipack.geometry import min_enclosing_circle

ALTERNATE = OUT / "pool.npy"


def run(out, cfg, initial):
    wall, cpu = time.perf_counter(), time.process_time()
    pool = np.load(ALTERNATE)
    model = Profile(*cfg["settings"])
    counts = Counter()
    best = initial
    with (out / "grid.jsonl").open("w") as log:
        for idx in range(cfg["part"], min(len(pool), 60000), 3):
            if time.perf_counter() - wall > 209.5:
                break
            target = (best - model.model.state.radius) * 1e6 + 0.0002
            base, U, hits, n, raw = model.solve(pool[idx], target, cfg["radius"], cfg["limit"], 0)
            counts.update(
                anchors=1,
                nodes=n,
                limited=int(n >= cfg["limit"] or raw == 512),
                raw=raw,
                corrected=len(hits),
            )
            for h in hits:
                trial = reconstruct(base, U, h)
                if np.max(abs(trial[:, 2])) > np.pi:
                    counts["angle_rejected"] += 1
                    continue
                r = min_enclosing_circle(trial[:, :2], trial[:, 2])[2]
                if r >= best - 1e-12:
                    counts["radius_rejected"] += 1
                    continue
                area = ContactPatches(trial, model.model.pairs, 1e-7).areas(trial)
                if max(area) > 1e-6:
                    counts["area_rejected"] += 1
                    continue
                details = {
                    "anchor": idx,
                    "q": h.astype(int).tolist(),
                    "target": target,
                    "mec_estimate": r,
                    "max_area": float(max(area)),
                }
                best = checkpoint(out, trial, best, counts, log, details)
                print(out.name, best, idx, flush=True)
            if counts["anchors"] % 1000 == 1:
                write_report(
                    out / "progress.json",
                    {"counts": counts, "best": best, "wall_s": time.perf_counter() - wall},
                )
    return {
        "source_official_radius": initial,
        "best_official_radius": best,
        "counts": counts,
        "search_wall_s": time.perf_counter() - wall,
        "search_cpu_s": time.process_time() - cpu,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=int, choices=range(1801, 1804))
    parser.add_argument("--run-id")
    args = parser.parse_args()
    out = Path("experiments/runs") / (args.run_id or f"r18b_s{args.seed}")
    cfg = {
        "seed": args.seed,
        "part": args.seed - 1801,
        "settings": [320, 0.54, 0.007, 825],
        "radius": 0.074,
        "limit": 80000,
        "budget_s": 210,
        "threads": THREAD_ENV,
        "pool_sha256": sha256_file(ALTERNATE),
        "modes_sha256": sha256_file(MODES),
    }
    sources = [
        Path("experiments") / n
        for n in (
            "r18/solve.py",
            "r18/alternate.py",
            "r18/alternate.cpp",
            "r17b/project.py",
            "r17b/pilot.py",
            "r17b/branch.cpp",
            "r17b/curvature.py",
            "r15/search.py",
            "r15/profile.cpp",
            "r14b/pose.py",
            "r14b/run.py",
            "r13c_stress.py",
            "r13c_stress.json",
            "r14a.py",
            "r12_search.py",
            "r7_contacts.py",
            "r6_area.py",
            "r5_area.py",
        )
    ]
    begin(
        out,
        BASE,
        cfg,
        "Second five-center tuple per orientation",
        "Alternate core choices improve the accepted file",
        sources,
    )
    report = run(out, cfg, score_file(BASE).score)
    write_report(out / "search.json", report)
    write_report(out / "result.json", verify(out, report))
    print(out.name, report)


if __name__ == "__main__":
    main()
