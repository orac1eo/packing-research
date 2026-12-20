"""Intermediate soft-mode reference with a wider integer error ball."""

import argparse
import time
from collections import Counter
from pathlib import Path

from r5_area import THREAD_ENV, write_report
from r6_area import verify
from r7_contacts import begin, checkpoint
from r12_search import INITIAL
from search import POOL, Reference, corrections, np, reconstruct, sha256_file

from semipack.caps import ContactPatches
from semipack.geometry import min_enclosing_circle
from semipack.official import score_file

BASE = Path("solutions/round15_official.json")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=int, choices=range(1601, 1607))
    parser.add_argument("--run-id")
    args = parser.parse_args()
    out = Path("experiments/runs") / (args.run_id or f"r16b_s{args.seed}")
    cfg = {
        "seed": args.seed,
        "slice": args.seed - 1601,
        "budget_s": 210,
        "threads": THREAD_ENV,
        "pool_sha256": sha256_file(POOL),
        "initial_sha256": sha256_file(INITIAL),
        "shift": [245, 65],
        "scale": [285, 0.008, 0.084, 115000],
        "target": 0.362,
    }
    files = [
        Path("experiments") / n
        for n in (
            "r16_search.py",
            "r15/search.py",
            "r14b/pose.py",
            "r14b/run.py",
            "r14b/assign.cpp",
            "r14b/solver.py",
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
        "Intermediate reference",
        "A wider integer search at an intermediate reference recovers a missing improvement",
        files,
    )
    initial = best = score_file(BASE).score
    start, cpu = time.perf_counter(), time.process_time()
    g = Reference(cfg["shift"])
    counts = Counter()
    pool = np.load(POOL)
    with (out / "grid.jsonl").open("w") as log:
        for idx in range(cfg["slice"], len(pool), 6):
            if time.perf_counter() - start > 209.5:
                break
            cutoff = (best - g.model.state.radius) * 1e6 - cfg["target"] + 0.0005
            base, U, hits, n = corrections(g, pool[idx], cfg, cutoff)
            counts.update(
                anchors=1, nodes=n, limited=int(n >= cfg["scale"][-1]), predicted=len(hits)
            )
            for h in hits[np.argsort(hits[:, 0])]:
                pred = g.model.state.radius + (cfg["target"] + h[0]) * 1e-6
                if pred > best + 5e-10:
                    break
                trial = reconstruct(base, U, h[1:])
                if np.max(abs(trial[:, 2])) > np.pi:
                    counts["angle_rejected"] += 1
                    continue
                areas = ContactPatches(trial, g.model.pairs, 1e-7).areas(trial)
                if max(areas) > 1e-6:
                    counts["area_rejected"] += 1
                    continue
                if min_enclosing_circle(trial[:, :2], trial[:, 2])[2] >= best - 1e-12:
                    counts["radius_rejected"] += 1
                    continue
                details = {
                    "anchor": idx,
                    "cutoff": cutoff,
                    "q": h[1:].astype(int).tolist(),
                    "predicted": pred,
                }
                best = checkpoint(out, trial, best, counts, log, details)
                print(out.name, best, flush=True)
            if counts["anchors"] % 500 == 1:
                write_report(
                    out / "progress.json",
                    {"counts": counts, "best": best, "wall_s": time.perf_counter() - start},
                )
    report = {
        "search_wall_s": time.perf_counter() - start,
        "search_cpu_s": time.process_time() - cpu,
        "best_official_radius": best,
        "source_official_radius": initial,
        "counts": counts,
        "reference_radius": g.model.state.radius,
    }
    write_report(out / "search.json", report)
    write_report(out / "result.json", verify(out, report))
    print(out.name, best, counts)


if __name__ == "__main__":
    main()
