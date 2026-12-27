"""Replay the remaining prefix and cross over the metric at fixed search parameters."""

import json
import time
from collections import Counter

import numpy as np
from _ledger import now_utc
from batch41 import CPP, complete, prepare
from metric42 import HERE, Metric, settings
from pilot41 import OUT, RUNS, Shell, input_bank, schedule, sha256_file, write_report
from recover42 import RECOVER, SOURCE

DEST = RUNS / "r42d_crossover"


def suffix(start):
    cfg = json.loads((SOURCE / "manifest.json").read_bytes())["config"]
    counts = Counter(json.loads((RECOVER / "result.json").read_bytes())["counts"])
    bank = np.load(input_bank(0))
    rank = np.load(OUT / "tasks0.npy")
    visits = np.load(SOURCE / "visited.npy")
    g = Shell(0, cfg["spread"], cfg["trust"])
    g.pad[:] = cfg["pad"]
    g.pad[g.fixed_pairs] = 0.00035
    pos = 0
    for tasks, ids in schedule(bank, rank, cfg):
        if pos == len(visits) or time.process_time() - start > 62:
            break
        assert np.array_equal(rank[ids], visits[pos : pos + len(ids)])
        if pos < counts["tasks"]:
            # Reconstruct the last lattice basis on every prefix batch.
            prepare(g, tasks, cfg["target"], cfg["reuse"])
        else:
            stats, trials = complete(g, tasks, cfg)
            counts.update(tasks=len(tasks), nodes=int(stats[:, 0].sum()), leaves=len(trials))
        pos += len(tasks)
    return counts


def crossed(k, start):
    bank = np.load(input_bank(k))
    rank = np.load(OUT / f"tasks{k}.npy")
    indices = [985, 1023, 1169, 1570, 4439, 6762, 9237] if k == 0 else [4870, 8843]
    select = np.unique(np.r_[np.arange(256), indices])
    ids = rank[select]
    tasks = bank[ids // 6].copy()
    tasks[:, 10] = ids % 6
    tasks = tasks[np.lexsort((tasks[:, 10], ids // 6, tasks[:, 0]))]
    old = Shell(k, 385, 1950)
    new = Metric(k, 160, 1950)
    result = []
    for seed in (4211 + k, 4213 + k):
        cfg = settings(seed)
        for g in (old, new):
            if time.process_time() - start > 76:
                return result
            g.pad[:] = cfg["pad"]
            g.pad[g.fixed_pairs] = 0.00035
            g.last = None
            stats, poses = complete(g, tasks, cfg)
            result.append(
                {
                    "seed": seed,
                    "method": type(g).__name__,
                    "tasks": len(tasks),
                    "nodes": int(stats[:, 0].sum()),
                    "leaves": len(poses),
                    "max_visits": int(stats[:, 0].max()),
                    "angles": [int(tasks[j, 0]) for j, _ in poses],
                }
            )
    return result


def main():
    DEST.mkdir()
    files = [
        CPP,
        HERE / "compare42.py",
        HERE / "metric42.py",
        SOURCE / "visited.npy",
        RECOVER / "result.json",
        SOURCE / "manifest.json",
        HERE.parent / "r41/batch41.py",
    ]
    write_report(
        DEST / "manifest.json",
        {
            "started": now_utc(),
            "method": "Matched metric comparison and suffix replay",
            "hypothesis": "Conditional whitening decreases the tree size at fixed limits.",
            "budget_cpu_s": 80,
            "inputs": {str(p): sha256_file(p) for p in files},
        },
    )
    wall, start = time.perf_counter(), time.process_time()
    r = {"combined": suffix(start)}
    print(r, flush=True)
    r["crossed"] = crossed(1, start) + crossed(0, start)
    r.update(cpu_s=time.process_time() - start, wall_s=time.perf_counter() - wall)
    write_report(DEST / "result.json", r)
    print(r)


if __name__ == "__main__":
    main()
