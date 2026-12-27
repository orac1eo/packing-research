"""Search for complete grids in the tails of the shell distribution."""

import argparse
import time
from collections import Counter
from pathlib import Path

import numpy as np
from curved import CPP, DATA, Curved
from geometric import check_angles
from grid36 import BASE, BEST, LEADER
from paired import RUNS, write_report
from pilot28 import order
from r6_area import verify
from r7_contacts import begin, checkpoint
from volume40 import ROOT

from semipack.geometry import min_enclosing_circle
from semipack.io import sha256_file, write_candidate
from semipack.official import score_file

HERE = Path("experiments/r40")


class Shell(Curved):
    skip = 0

    def angles(self, base, count):
        return super().angles(base, count + self.skip)[self.skip :]


def config(seed):
    arm = (seed - 4001) // 2
    return {
        "seed": seed,
        "branch": (seed - 4001) % 2,
        "tilts": 2,
        "skip": 2 if arm == 2 else 0,
        "budget_s": 300,
        "schedule": "periodic",
        "outside": arm == 1,
        "spread": 390,
        "trust": 1150,
        "radius": [0.069, 0.061, 0.065][arm],
        "pad": 0.0028,
        "target": BEST - 1e-10,
        "block": 14000,
        "limit": 100000,
        "reuse": 1450,
    }


def scan(g, pool, cfg, out, start):
    stats = Counter()
    best = BEST
    nearest = None
    failed = None
    with (out / "grid.jsonl").open("w") as log:
        for idx in order(pool, 0, 1, cfg["block"]):
            if time.perf_counter() - start > cfg["budget_s"] - 2:
                break
            row = pool[idx]
            stats.update(frames=1, outside=int(row[-1] == 0))
            for tilt, n, h, poses in g.candidates(
                row[:10], cfg["target"], cfg["radius"], cfg["limit"], cfg["tilts"], cfg["reuse"]
            ):
                stats.update(nodes=n, leaves=h, caps=int(n >= cfg["limit"] or h >= 512))
                for p in poses:
                    if max(abs(p[:, 2])) > np.pi:
                        stats["wrapped"] += 1
                        continue
                    q, areas, change = check_angles(p, g.model.pairs)
                    radius = min_enclosing_circle(p[:, :2], p[:, 2])[2]
                    stats.update(
                        smaller=int(radius < BEST),
                        below_leader=int(radius < LEADER),
                        patch_pass=int(q is not None),
                    )
                    info = {
                        "index": int(idx),
                        "anchor": row.tolist(),
                        "tilt": tilt + cfg["skip"],
                        "angle8": change,
                        "max_area": float(max(areas)),
                        "radius": radius,
                        "bad": g.model.edges[areas > 1e-6].tolist(),
                    }
                    if q is not None and radius < best + 2e-9:
                        best = checkpoint(out, q, best, stats, log, info)
                    elif (
                        q is None
                        and radius < BEST
                        and (nearest is None or max(areas) < nearest["max_area"])
                    ):
                        nearest, failed = info, p
            if stats["frames"] % 2000 == 1 or stats["frames"] == cfg["block"]:
                data = {"best": best, "counts": stats, "nearest": nearest}
                write_report(out / "progress.json", data)
                if stats["frames"] == cfg["block"]:
                    write_report(out / "prefix.json", data)
        if failed is not None:
            path = out / "rejected.json"
            nearest["sha256"] = write_candidate(
                path, [dict(zip(("x", "y", "theta"), v, strict=True)) for v in failed]
            )
            verdict = score_file(path)
            nearest["errors"] = verdict.errors
            if verdict.valid:
                best = checkpoint(out, failed, best, stats, log, nearest)
    return {
        "counts": stats,
        "nearest": nearest,
        "best_official_radius": best,
        "source_official_radius": BEST,
    }


def run(out, cfg, cls=Shell, extra=()):
    bank = ROOT / f"{cfg['schedule']}{cfg['branch']}.npy"
    cfg["bank_sha256"] = sha256_file(bank)
    begin(
        out,
        BASE,
        cfg,
        "Conditional shell enumeration",
        "Additional tilt slices or phase-ranked assignments complete below the incumbent.",
        [
            CPP,
            DATA,
            bank,
            HERE / "pilot40.py",
            HERE / "volume40.py",
            Path("experiments/r38/curved.py"),
            *extra,
        ],
    )
    start, cpu = time.perf_counter(), time.process_time()
    pool = np.load(bank)
    if cfg["outside"]:
        pool = pool[pool[:, -1] == 0]
    if "offset" in cfg:
        pool = pool[cfg["offset"] :]
    g = cls(cfg["branch"], cfg["spread"], cfg["trust"])
    g.skip = cfg["skip"]
    g.pad[:] = cfg["pad"]
    g.pad[g.fixed_pairs] = 0.00035
    report = scan(g, pool, cfg, out, start)
    report.update(search_wall_s=time.perf_counter() - start, search_cpu_s=time.process_time() - cpu)
    write_report(out / "search.json", report)
    write_report(out / "result.json", verify(out, report))
    print(cfg["seed"], report["best_official_radius"], report["counts"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("seed", type=int, choices=range(4001, 4007))
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    run(args.out or RUNS / f"r40c_s{args.seed}", config(args.seed))
