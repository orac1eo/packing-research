"""Complete saved arc pairs and audit every retained grid."""

import argparse
import json
import time
from collections import Counter
from pathlib import Path

import numpy as np
from arcs51 import HERE
from control49 import TRUST, model
from paired import RUNS, sha256_file, write_report
from pilot41 import BASE, BEST, begin, input_bank, try_pose, verify
from runner50 import SOURCES, batches
from section49 import CAP, decode, prepare, solve

LIMIT = 180000


def validate_rows(data, parity):
    if data.ndim != 2 or data.shape[1] != 15 or not np.isfinite(data).all():
        raise ValueError("Wrong task shape or a nonfinite entry")
    if not (data[:, 0] % 2 == parity).all() or not (data[:, 3] < data[:, 4]).all():
        raise ValueError("Incorrect core parity or support order")
    if not (data[:, :9] == np.rint(data[:, :9])).all() or np.any(np.diff(data[:, 12]) > 0):
        raise ValueError("Expected sorted proposals with integer coordinates")


def run(out, seed, wall):
    k, parity = divmod(seed - 5131, 2)
    previous = RUNS / f"r51c_s{seed - 10}"
    src = previous / "tasks.npy"
    record = previous / "result.json"
    cfg = {
        "seed": seed,
        "budget_s": wall,
        "branch": k,
        "parity": parity,
        "trust": TRUST,
        "limit": LIMIT,
        "window": 0.102,
        "offset": 13,
        "reuse": 6200,
    }
    begin(
        out,
        BASE,
        cfg,
        "Conditional completion of the joined support pairs",
        "A 27-variable section from the new scan improves the pinned record.",
        [*SOURCES, HERE / "complete51.py", HERE / "scan51.py", input_bank(k), src, record],
    )
    start, cpu = time.monotonic(), time.process_time()
    if sha256_file(src) != json.loads(record.read_bytes())["tasks_sha256"]:
        raise ValueError("Schedule digest differs from the generated file")
    data = np.load(src)
    validate_rows(data, parity)
    g = model(k)
    bank = np.load(input_bank(k))
    counts = Counter()
    visited = []
    total = {
        "best_official_radius": BEST,
        "source_official_radius": BEST,
        "counts": counts,
        "proposed": len(data),
        "nearest": None,
    }
    with (out / "grid.jsonl").open("w") as log:
        for ids in batches(data, bank, np.arange(len(data)), True):
            if time.monotonic() - start > wall - 5:
                break
            rows = data[ids]
            tasks = bank[rows[:, 0].astype(int)].copy()
            tasks[:, 10] = rows[:, 1]
            args, meta = prepare(g, tasks, rows, cfg["reuse"])
            stats, hits = solve(args, cfg["window"], TRUST, LIMIT, cfg["offset"])
            counts.update(
                tasks=len(ids),
                nodes=int(stats[:, 0].sum()),
                leaves=len(hits),
                caps=int(((stats[:, 0] >= LIMIT) | (stats[:, 1] >= CAP)).sum()),
            )
            visited.append(ids)
            for j, p in decode(meta, stats, hits):
                try_pose(g, p, tasks[j], ids[j], total, log, out)
            if len(visited) % 24 == 1 or len(hits):
                write_report(out / "progress.json", total)
    ids = np.concatenate(visited) if visited else np.empty(0, int)
    assert len(np.unique(ids)) == len(ids)
    np.save(out / "visited.npy", ids)
    total.update(
        search_cpu_s=time.process_time() - cpu,
        search_wall_s=time.monotonic() - start,
        visited_sha256=sha256_file(out / "visited.npy"),
        remaining=len(data) - len(ids),
        cores_visited=len(np.unique(data[ids, 0])),
    )
    write_report(out / "search.json", total)
    write_report(out / "result.json", verify(out, total))
    print(seed, counts, total["best_official_radius"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("seed", type=int, choices=range(5131, 5135))
    parser.add_argument("--wall", type=int, default=220)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    if not 10 <= args.wall <= 490:
        raise ValueError("Expected 10 through 490 seconds")
    run(args.out or RUNS / f"r51d_s{args.seed}", args.seed, args.wall)
