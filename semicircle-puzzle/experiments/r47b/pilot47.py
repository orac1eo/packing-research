"""Complete every new core in both branch charts with its corrected angle."""

import argparse
import subprocess
import time
from pathlib import Path

import numpy as np
from angle47 import HERE, MICRO, begin, finish
from batch41 import CAP, CPP, complete
from check47 import OUT
from paired import RUNS
from pilot41 import BEST, SUPPORT, Shell
from r5_area import exact_areas

from semipack.geometry import min_enclosing_circle
from semipack.io import write_candidate
from semipack.official import score_file

SOURCE = OUT / "rescued.npy"
BUDGET = 195


def run(out):
    settings = [(0.096, 400000), (0.11, 2000000)]
    start = begin(
        out,
        "At least one rescued core gives a new completion below the incumbent.",
        195,
        [HERE / "pilot47.py", CPP, SOURCE, OUT / "result.json"],
        pilot_wall_s=BUDGET,
        settings=settings,
        tilts=6,
        branches=[0, 1],
        spread=410,
        trust=1600,
        fixed_pad=0.0015,
        pad=0.006,
        radius=SUPPORT + 3e-10,
    )
    bank = np.load(SOURCE)
    trials = []
    models = [Shell(k, 410, 1600) for k in range(2)]
    for g in models:
        g.pad[:] = 0.006
        g.pad[g.fixed_pairs] = 0.0015
    for radius, limit in settings:
        for j in range(6):
            for idx, b in enumerate(bank):
                for k, g in enumerate(models):
                    if time.monotonic() - start[0] > BUDGET - 13:
                        return
                    keys = np.r_[b[:10], j, 0][None]
                    cfg = {
                        "limit": limit,
                        "radius": radius,
                        "target": SUPPORT + 3e-10,
                        "trust": 1600,
                        "reuse": 1700,
                    }
                    stats, poses = complete(g, keys, cfg)
                    hits = []
                    for _, p in poses:
                        p[8, 2] = (round(p[8, 2] * MICRO) + b[10]) / MICRO
                        r = min_enclosing_circle(p[:, :2], p[:, 2])[2]
                        a = exact_areas(p, g.model.pairs)
                        q = {"radius": r, "max_area": float(max(a))}
                        if max(a) < 1e-6 and r < BEST and max(abs(p[:, 2])) <= np.pi:
                            path = out / f"candidate_{len(trials)}_{len(hits)}.json"
                            q["sha256"] = write_candidate(
                                path, [dict(zip(("x", "y", "theta"), r, strict=True)) for r in p]
                            )
                            value = score_file(path)
                            q.update(valid=value.valid, score=value.score)
                            subprocess.run(
                                [".venv/bin/semipack", "validate", str(path)], check=False
                            )
                            subprocess.run([".venv/bin/semipack", "audit", str(path)], check=False)
                        hits.append(q)
                    trials.append(
                        {
                            "branch": k,
                            "core": idx,
                            "tilt": j,
                            "window": radius,
                            "nodes": int(stats[0, 0]),
                            "leaves": len(poses),
                            "capped": bool(stats[0, 0] >= limit or len(poses) >= CAP),
                            "hits": hits,
                        }
                    )
                    finish(out, start, trials=trials)
            print(
                radius,
                j,
                len(trials),
                sum(a["nodes"] for a in trials),
                sum(a["leaves"] for a in trials),
                flush=True,
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=RUNS / "r47b_pilot")
    run(parser.parse_args().out)
