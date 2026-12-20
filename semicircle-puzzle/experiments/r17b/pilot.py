"""Enumerate a rotation-ordered error ball with relaxed pair and wall cuts."""

from __future__ import annotations

import argparse
import json
import time
from collections import Counter
from pathlib import Path

from project import Profile, np, sha256_file
from r5_area import THREAD_ENV, write_report
from r6_area import verify
from r7_contacts import begin, checkpoint
from r12_search import INITIAL
from search import POOL, reconstruct

from semipack.caps import ContactPatches
from semipack.geometry import min_enclosing_circle
from semipack.io import round_placements, serialize
from semipack.official import score_file

BASE = Path("solutions/round15_official.json")
MODES = Path("experiments/runs/r17d_modes/result.json")
PARAMS = ((260, 0.47, 0.008, 730, 0.072), (435, 0.63, 0.0078, 980, 0.069))


def order(pool, part):
    """Process the best profiles first, sharing a basis across nearby angles."""
    for start in range(0, len(pool), 45000):
        index = np.arange(start, min(start + 45000, len(pool)))
        yield from index[np.argsort(pool[index, 0])][part::3]


def search(out, cfg, best):
    start, cpu = time.perf_counter(), time.process_time()
    g = Profile(*cfg["settings"][:4])
    pool = np.load(POOL)
    counts = Counter()
    with (out / "grid.jsonl").open("w") as log:
        for idx in order(pool, cfg["part"]):
            if time.perf_counter() - start > 479.5:
                break
            target = (best - g.model.state.radius) * 1e6 + 0.0002
            base, U, hits, n, raw = g.solve(
                pool[idx], target, cfg["settings"][-1], cfg["limit"], cfg["reuse"]
            )
            if g.last[0] == pool[idx, 0]:
                reused = int(idx)
                counts["bases"] += 1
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
                areas = ContactPatches(trial, g.model.pairs, 1e-7).areas(trial)
                if max(areas) > 1e-6:
                    counts["area_rejected"] += 1
                    counts[f"worst_{np.argmax(areas)}"] += 1
                    continue
                details = {
                    "anchor": int(idx),
                    "basis": reused,
                    "target": target,
                    "q": h.astype(int).tolist(),
                    "mec_estimate": r,
                    "max_area": float(max(areas)),
                }
                best = checkpoint(out, trial, best, counts, log, details)
                print(out.name, best, idx, flush=True)
            if counts["anchors"] % 1000 == 1:
                write_report(
                    out / "progress.json",
                    {"counts": counts, "best": best, "wall_s": time.perf_counter() - start},
                )
    return {
        "search_wall_s": time.perf_counter() - start,
        "search_cpu_s": time.process_time() - cpu,
        "best_official_radius": best,
        "counts": counts,
        "reference_radius": g.model.state.radius,
    }


def replay(out):
    cfg = json.loads((out / "manifest.json").read_text())["config"]
    if sha256_file(POOL) != cfg["pool_sha256"] or sha256_file(MODES) != cfg["modes_sha256"]:
        raise ValueError("Changed input")
    g = Profile(*cfg["settings"][:4])
    pool = np.load(POOL)
    retained = BASE
    for line in (out / "grid.jsonl").read_text().splitlines():
        rec = json.loads(line)
        g.last = None
        params = (rec["target"], cfg["settings"][-1], cfg["limit"], cfg["reuse"])
        g.solve(pool[rec["basis"]], *params)
        b, U, hits, _, _ = g.solve(pool[rec["anchor"]], *params)
        if not np.any(np.all(hits == rec["q"], axis=1)):
            raise ValueError("Correction missing")
        poses = reconstruct(b, U, rec["q"])
        rows = [dict(zip(("x", "y", "theta"), map(float, p), strict=True)) for p in poses]
        path = out / "incumbents" / rec["file"]
        if (
            serialize(round_placements(rows)) != path.read_text()
            or sha256_file(path) != rec["sha256"]
        ):
            raise ValueError("Failed byte replay")
        if rec["valid"]:
            retained = path
    if retained.read_bytes() != (out / "candidate.json").read_bytes():
        raise ValueError("Unexpected candidate")
    print(out.name, "reproduced", sha256_file(retained))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("seed", type=int, choices=range(1701, 1707))
    parser.add_argument("--run-id")
    parser.add_argument("--replay", action="store_true")
    args = parser.parse_args()
    out = Path("experiments/runs") / (args.run_id or f"r17b_s{args.seed}")
    if args.replay:
        replay(out)
        return
    arm, part = divmod(args.seed - 1701, 3)
    cfg = {
        "seed": args.seed,
        "part": part,
        "settings": PARAMS[arm],
        "reuse": 540,
        "limit": 40000,
        "budget_s": 480,
        "threads": THREAD_ENV,
        "pool_sha256": sha256_file(POOL),
        "modes_sha256": sha256_file(MODES),
        "initial_sha256": sha256_file(INITIAL),
    }
    sources = [
        Path("experiments") / n
        for n in (
            "r17b/pilot.py",
            "r17b/project.py",
            "r17b/branch.cpp",
            "r17b/curvature.py",
            "r15/search.py",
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
        "Quadratic slack correction with early wall cuts",
        "Recovery of first-order violations improves the integer search",
        sources,
    )
    best = score_file(BASE).score
    report = search(out, cfg, best) | {"source_official_radius": best}
    write_report(out / "search.json", report)
    write_report(out / "result.json", verify(out, report))
    print(out.name, report, flush=True)


if __name__ == "__main__":
    main()
