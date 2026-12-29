"""Schedule 27-variable sections across both complete physical banks."""

import argparse
import time
from functools import lru_cache
from pathlib import Path

import numpy as np
import support49
from arcs51 import HERE, SOURCES, H, W, join
from double46 import other
from paired import RUNS, sha256_file, write_report
from partition46 import Triangles
from pilot41 import Shell, input_bank
from support46 import declare, support_rows

KEEP = 65000
TILTS = 6
BUDGET = 580


def priority(m, k, index, key, p, o, hits):
    score, budget, penalty = support49.moments(m, k, key, p, o, hits, TILTS)
    ix, t = np.indices(score.shape).reshape(2, -1)
    return np.column_stack(
        (np.full(len(ix), index), t, hits[ix], score[ix, t], budget[ix, t], penalty[ix, t])
    )


def retain(rows, keep):
    if len(rows) <= keep:
        return rows
    # Preserve encounter order between rows with equal likelihood.
    order = np.argsort(-rows[:, 12], kind="stable")
    return rows[order[:keep]]


def run(out, seed):
    k, parity = divmod(seed - 5121, 2)
    declare(
        out,
        "One-fixed support join on alternating cores",
        "The joined scan reaches at least 53,700 distinct cores per chart.",
        [*SOURCES, HERE / "scan51.py", input_bank(k), RUNS / "r51b_join/result.json"],
        BUDGET,
        seed_number=seed,
        wall_limit_s=BUDGET,
        branch=k,
        parity=parity,
        high=H,
        width=W,
        keep=KEEP,
        tilts=TILTS,
    )
    start, cpu = time.monotonic(), time.process_time()
    support49.curvature = lru_cache(maxsize=1)(support49.curvature)
    bank = np.load(input_bank(k))
    model = Triangles(Shell(k), k)
    triples = np.ascontiguousarray(other(model), np.int32)
    order = np.arange(parity, len(bank), 2)
    best = np.empty((0, 15))
    totals = np.zeros(len(order), np.int32)
    done = 0
    for block in range(0, len(order), 512):
        indices = order[block : block + 512]
        points, origin = support_rows(model.g, bank[indices])
        new = []
        for n, i in enumerate(indices):
            hits = join(points[n], origin[n], triples)
            totals[done] = len(hits)
            done += 1
            if len(hits):
                new.append(priority(model, k, i, bank[i], points[n], origin[n], hits))
        if new:
            best = retain(np.vstack([best, *new]), KEEP)
        if block % 4096 == 0:
            write_report(
                out / "progress.json",
                {"cores": done, "hits": int(totals.sum()), "elapsed": time.monotonic() - start},
            )
        if time.monotonic() - start > BUDGET - 8:
            break
    best = best[np.argsort(-best[:, 12], kind="stable")]
    np.save(out / "tasks.npy", best)
    np.save(out / "counts.npy", totals[:done])
    result = {
        "branch": k,
        "parity": parity,
        "cores": done,
        "unvisited": len(order) - done,
        "hits": int(totals.sum()),
        "cores_with_hits": int(np.count_nonzero(totals)),
        "saved": len(best),
        "represented": len(np.unique(best[:, 0])),
        "tasks_sha256": sha256_file(out / "tasks.npy"),
        "counts_sha256": sha256_file(out / "counts.npy"),
        "wall_s": time.monotonic() - start,
        "cpu_s": time.process_time() - cpu,
    }
    write_report(out / "result.json", result)
    print(result)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("seed", type=int, choices=range(5121, 5125))
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    run(args.out or RUNS / f"r51c_s{args.seed}", args.seed)
