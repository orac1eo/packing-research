"""Continue the two-fixed support sections, without assuming which wall can be third."""

import argparse
import time
from collections import Counter
from pathlib import Path

import numpy as np
from control48 import SOURCE, TRUST, model
from paired import RUNS, sha256_file, write_report
from pilot41 import BASE, BEST, begin, input_bank, try_pose, verify
from section48 import CAP, CPP, decode, prepare, solve
from support48 import HERE as PRIOR
from support48 import OUT

HERE = Path("experiments/r49")
OLD = RUNS / "r48b_pilot/visited.npy"
SOURCES = [
    HERE / "fixed49.py",
    CPP,
    SOURCE,
    OLD,
    *[PRIOR / f"{n}48.py" for n in ("control", "section", "support")],
]
WINDOW = 0.094
OFFSET = 8
LIMIT = 250000


def missing(size, previous, k):
    old = previous[previous[:, 0] == k, 1]
    if len(np.unique(old)) != len(old) or (old < 0).any() or (old >= size).any():
        raise ValueError("Bad archived task identifiers")
    return np.setdiff1d(np.arange(size), old)


def batches(rows, bank, order):
    for start in range(0, len(order), 4000):
        block = order[start : start + 4000]
        for j in np.unique(rows[block, 4]):
            ids = block[rows[block, 4] == j]
            angles = bank[rows[ids, 0].astype(int), 0]
            ids = ids[np.argsort(angles, kind="stable")]
            for i in range(0, len(ids), 96):
                yield ids[i : i + 96]


def run(out, seed):
    k = seed - 4911
    data_path = OUT / f"tasks{k}.npy"
    files = [*SOURCES, data_path, input_bank(k)]
    config = {
        "seed": seed,
        "branch": k,
        "window": WINDOW,
        "offset": OFFSET,
        "limit": LIMIT,
        "trust": TRUST,
        "budget_s": 720,
        "reuse": 4500,
    }
    begin(
        out,
        BASE,
        config,
        "Complete the R48 list of prescribed integer support centers",
        "A smaller depth offset completes the saved priority list and finds a smaller grid.",
        files,
    )
    start, cpu = time.monotonic(), time.process_time()
    g = model(k)
    rows = np.load(data_path)
    bank = np.load(input_bank(k))
    remaining = missing(len(rows), np.load(OLD), k)
    visited = []
    counts = Counter()
    state = {
        "best_official_radius": BEST,
        "source_official_radius": BEST,
        "counts": counts,
        "nearest": None,
    }
    with (out / "grid.jsonl").open("w") as log:
        for ix in batches(rows, bank, remaining):
            if time.monotonic() - start > config["budget_s"] - 5:
                break
            data = rows[ix]
            tasks = bank[data[:, 0].astype(int)].copy()
            tasks[:, 10] = data[:, 1]
            args, meta = prepare(g, tasks, data, config["reuse"])
            stats, hits = solve(args, WINDOW, TRUST, LIMIT, OFFSET)
            visited.append(ix)
            counts.update(
                tasks=len(ix),
                nodes=int(stats[:, 0].sum()),
                leaves=len(hits),
                caps=int(((stats[:, 0] >= LIMIT) | (stats[:, 1] >= CAP)).sum()),
            )
            for j, p in decode(meta, stats, hits):
                try_pose(g, p, tasks[j], ix[j], state, log, out)
            if len(visited) % 24 == 1 or len(hits):
                write_report(out / "progress.json", state)
    ids = np.concatenate(visited)
    assert len(np.unique(ids)) == len(ids) and np.isin(ids, remaining).all()
    np.save(out / "visited.npy", ids)
    state.update(
        search_wall_s=time.monotonic() - start,
        search_cpu_s=time.process_time() - cpu,
        previous=len(rows) - len(remaining),
        unvisited=len(remaining) - len(ids),
        visited_sha256=sha256_file(out / "visited.npy"),
    )
    write_report(out / "search.json", state)
    write_report(out / "result.json", verify(out, state))
    print(seed, counts, state["unvisited"])


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("seed", type=int, choices=(4911, 4912))
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    run(args.out or RUNS / f"r49b_s{args.seed}", args.seed)
