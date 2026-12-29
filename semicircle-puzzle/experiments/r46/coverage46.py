"""Replay the actual production windows with and without partial norm limits."""

import json
import time

import numpy as np
from _ledger import now_utc
from audit45 import encode, pose, task_for
from batch41 import CPP, N, prepare, solve
from bench46 import PRIOR
from order46 import HERE
from paired import RUNS, sha256_file, write_report
from pilot46 import DualProjected, Projected, config
from tail45 import configure

OUT = RUNS / "r46c_actual"


def threshold(delta: np.ndarray, offset: int) -> float:
    """Smallest final radius that admits all prefixes at this offset."""
    fractions = np.minimum(1.0, (np.arange(1, N + 1) + offset) / N)
    return float(np.sqrt(np.max(np.cumsum(delta[::-1] ** 2) / fractions)))


def check(g, cfg, case):
    z = pose(HERE.parents[1] / case["path"])
    task = task_for(g, z)
    args, meta = prepare(g, task, case["score"] + 1e-9, 0)
    v, _ = encode(meta, z)
    delta = args[0][0] @ v - args[1][0]
    rows = []
    for offset in (31, 8, 4, 2, 0):
        minimum = threshold(delta, offset)
        t = time.process_time()
        stats, hits = solve(args, cfg["limit"], cfg["radius"], cfg["trust"], offset)
        match = bool(((hits == v).all(axis=1)).any())
        cap = bool(stats[0, 0] >= cfg["limit"] or len(hits) == 512)
        if not cap and match != (minimum <= cfg["radius"]):
            raise AssertionError("Predicted and directly observed membership differ.")
        rows.append(
            {
                "offset": offset,
                "threshold": minimum,
                "nodes": int(stats[0, 0]),
                "hits": len(hits),
                "cap": cap,
                "match": match,
                "cpu_s": time.process_time() - t,
            }
        )
    return {"seed": cfg["seed"], "file": case["path"], "records": rows}


def main():
    start, cpu = time.monotonic(), time.process_time()
    OUT.mkdir()
    cases = json.loads(PRIOR.read_bytes())["records"]
    files = [
        HERE / "coverage46.py",
        HERE / "pilot46.py",
        HERE / "order46.py",
        HERE.parent / "r45b/projected45.py",
        HERE.parent / "r45b/audit45.py",
        CPP,
        CPP.parent / "batch41.py",
        PRIOR,
        *[HERE.parents[1] / c["path"] for c in cases],
    ]
    write_report(
        OUT / "manifest.json",
        {
            "started": now_utc(),
            "method": "Direct archival replay and per-prefix thresholds",
            "hypothesis": "Offset eight retains all matched production controls in the wide window.",
            "budget_cpu_s": 90,
            "seeds": [4631, 4632, 4633, 4634],
            "inputs": {str(p): sha256_file(p) for p in files},
        },
    )
    records = []
    for seed in range(4631, 4635):
        cfg = config(seed)
        factory = DualProjected if cfg["dual"] else Projected
        g = factory(cfg["branch"], cfg["spread"], cfg["trust"])
        configure(g, cfg)
        for case in cases:
            if case["branch"] == cfg["branch"]:
                records.append(check(g, cfg, case))
            if time.process_time() - cpu > 84:
                break
        print(
            seed,
            np.sum(
                [[int(r["match"]) for r in s["records"]] for s in records if s["seed"] == seed],
                axis=0,
            ),
            flush=True,
        )
        if time.process_time() - cpu > 84:
            break
    write_report(
        OUT / "result.json",
        {
            "records": records,
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.monotonic() - start,
        },
    )


if __name__ == "__main__":
    main()
