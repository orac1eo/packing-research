"""Solve for simultaneous integer corrections after anchoring five center positions."""

import argparse
import time
from collections import Counter
from pathlib import Path

from r5_area import THREAD_ENV, write_report
from r6_area import verify
from r7_contacts import begin, checkpoint
from r13c import BASE
from r14c import ARMS

# isort: split
import numpy as np
from pose import FREE, Geometry
from solver import assign

from semipack.caps import ContactPatches
from semipack.geometry import min_enclosing_circle
from semipack.io import sha256_file
from semipack.official import score_file

ROOT = Path("experiments/runs")
SCALES = {"wide": (410, 0.010, 0.080, 190000), "near": (160, 0.009, 0.086, 250000)}
TARGET = 0.40


def reconstruct(base, transform, q):
    trial = base.copy()
    trial.ravel()[FREE] += transform @ q
    return trial * 1e-6


def search(out, config, best):
    wall, cpu = time.perf_counter(), time.process_time()
    counts = Counter()
    g = Geometry()
    pool = np.load(config["pool"])
    spread, mean, radius, limit = config["scale"]
    with (out / "grid.jsonl").open("w") as log:
        for idx, anchor in enumerate(pool):
            if time.perf_counter() - wall > 479.5:
                break
            counts["anchors"] += 1
            frame = g.frame(anchor, config["profile_radius"])
            if frame is None:
                continue
            b, U, T, z, e, J = g.system(frame, TARGET, spread, mean)
            cutoff = (best - g.model.state.radius) * 1e6 - TARGET + 0.0005
            hit, n = assign(T, z, e, J, g.dual, radius, cutoff, limit)
            counts["nodes"] += n
            counts["limited"] += int(n >= limit)
            counts["predicted"] += len(hit)
            for h in hit[np.argsort(hit[:, 0])]:
                pred = g.model.state.radius + (TARGET + h[0]) * 1e-6
                if pred > best + 5e-10:
                    break
                trial = reconstruct(b, U, h[1:])
                if np.max(abs(trial[:, 2])) > np.pi:
                    counts["angle_rejected"] += 1
                    continue
                areas = ContactPatches(trial, g.model.pairs, 1e-7).areas(trial)
                if max(areas) > 1e-6:
                    counts["area_rejected"] += 1
                    counts[f"worst_{np.argmax(areas)}"] += 1
                    continue
                if min_enclosing_circle(trial[:, :2], trial[:, 2])[2] >= best - 1e-12:
                    counts["radius_rejected"] += 1
                    continue
                best = checkpoint(
                    out,
                    trial,
                    best,
                    counts,
                    log,
                    {
                        "anchor": idx,
                        "cutoff": cutoff,
                        "q": h[1:].astype(int).tolist(),
                        "predicted": pred,
                        "max_area": float(max(areas)),
                        "largest_move": float(max(abs(U @ h[1:]))),
                    },
                )
                print(out.name, idx, best, flush=True)
            if idx % 50 == 0:
                write_report(
                    out / "progress.json",
                    {"best": best, "counts": counts, "wall_s": time.perf_counter() - wall},
                )
    return {
        "best_official_radius": best,
        "counts": counts,
        "search_wall_s": time.perf_counter() - wall,
        "search_cpu_s": time.process_time() - cpu,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=int, choices=(1411, 1412))
    parser.add_argument("arm", choices=SCALES)
    parser.add_argument("--run-id")
    args = parser.parse_args()
    pool = ROOT / f"r14c_s{args.seed + 10}" / "pool.npy"
    out = ROOT / (args.run_id or f"r14b_{args.arm}_s{args.seed}")
    config = {
        "seed": args.seed,
        "pool": str(pool),
        "pool_sha256": sha256_file(pool),
        "profile_radius": ARMS[args.seed + 10][0],
        "budget_s": 480,
        "scale": SCALES[args.arm],
        "target": TARGET,
        "threads": THREAD_ENV,
    }
    sources = [
        Path(__file__).with_name(n) for n in ("pose.py", "solver.py", "run.py", "assign.cpp")
    ]
    sources += [
        Path("experiments") / n
        for n in (
            "r14a.py",
            "r14c.py",
            "r13c_stress.py",
            "r13c_stress.json",
            "r8_grid.py",
            "r12_search.py",
            "r7_contacts.py",
            "r6_area.py",
            "r5_area.py",
        )
    ]
    begin(
        out,
        BASE,
        config,
        "Integer corrections in projected contact coordinates",
        "Small joint stress losses can coexist with large tangential motion on the grid",
        sources,
    )
    best = score_file(BASE).score
    report = search(out, config, best) | {"source_official_radius": best}
    write_report(out / "search.json", report)
    write_report(out / "result.json", verify(out, report))
    print(report)


if __name__ == "__main__":
    main()
