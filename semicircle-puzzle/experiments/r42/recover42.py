"""Replay the full rejected prefix, preserving every rejected grid for diagnostics."""

import json
import time
from collections import Counter

import numpy as np
from _ledger import now_utc
from batch41 import CPP, complete
from metric42 import HERE
from pilot41 import OUT, RUNS, SUPPORT, Shell, input_bank, schedule, sha256_file, write_report

from semipack.geometry import min_enclosing_circle
from semipack.io import write_candidate
from semipack.official import score_file

SOURCE = RUNS / "r41d_s4113"
RECOVER = RUNS / "r42a_recover"


def main():
    RECOVER.mkdir()
    cfg = json.loads((SOURCE / "manifest.json").read_bytes())["config"]
    bank = np.load(input_bank(0))
    rank = np.load(OUT / "tasks0.npy")
    visits = np.load(SOURCE / "visited.npy")
    files = [
        SOURCE / "visited.npy",
        SOURCE / "manifest.json",
        SOURCE / "result.json",
        HERE / "recover42.py",
        HERE.parent / "r41/batch41.py",
        HERE.parent / "r41/pilot41.py",
        CPP,
    ]
    write_report(
        RECOVER / "manifest.json",
        {
            "method": "Replay and group printed centers",
            "hypothesis": "The sub-leader rejected vectors have distinct center sets.",
            "started": now_utc(),
            "seed": 4113,
            "budget_cpu_s": 155,
            "inputs": {str(p): sha256_file(p) for p in files},
        },
    )
    wall, cpu = time.perf_counter(), time.process_time()
    g = Shell(0, cfg["spread"], cfg["trust"])
    g.pad[:] = cfg["pad"]
    g.pad[g.fixed_pairs] = 0.00035
    info = []
    counts = Counter()
    for tasks, ids in schedule(bank, rank, cfg):
        pos = counts["tasks"]
        if pos == len(visits) or time.process_time() - cpu > 152:
            break
        assert np.array_equal(rank[ids], visits[pos : pos + len(ids)])
        stats, trials = complete(g, tasks, cfg)
        counts.update(tasks=len(tasks), nodes=int(stats[:, 0].sum()), leaves=len(trials))
        for j, p in trials:
            path = RECOVER / f"trial_{len(info):03}.json"
            sha = write_candidate(path, [dict(zip(("x", "y", "theta"), v, strict=True)) for v in p])
            r = min_enclosing_circle(p[:, :2], p[:, 2])[2]
            result = score_file(path)
            counts.update(below_leader=int(r < SUPPORT), valid=int(result.valid))
            info.append(
                {
                    "file": path.name,
                    "sha256": sha,
                    "row": tasks[j].tolist(),
                    "priority_index": int(ids[j]),
                    "radius": r,
                    "valid": result.valid,
                    "errors": result.errors,
                }
            )
        if trials:
            write_report(RECOVER / "leaves.json", info)
            print(counts, flush=True)
    centers = {
        tuple(i[k] for i in json.loads((RECOVER / q["file"]).read_bytes()) for k in ("x", "y"))
        for q in info
        if q["radius"] < SUPPORT
    }
    r = {
        "counts": counts,
        "complete": counts["tasks"] == len(visits),
        "center_sets": len(centers),
        "indices": sorted({p["priority_index"] for p in info}),
        "cpu_s": time.process_time() - cpu,
        "wall_s": time.perf_counter() - wall,
    }
    write_report(RECOVER / "result.json", r)
    print(r)


if __name__ == "__main__":
    main()
