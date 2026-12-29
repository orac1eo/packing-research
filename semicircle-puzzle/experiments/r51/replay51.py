"""Replay the production narrow joins and the D search on historical integer grids."""

import argparse
import json
import time
from pathlib import Path

import numpy as np
from arcs51 import HERE, ONE, SOURCES, UP, join, other
from complete51 import LIMIT, TRUST, decode, model, prepare, solve
from control import rel
from control49 import fixture
from paired import RUNS, write_report
from partition46 import Triangles
from scan51 import priority
from support46 import declare, support_rows


def recover(m, k, item):
    row, grid, task = fixture(item)
    ref = item["reference"]
    p, o = support_rows(m.g, task)
    triples = np.ascontiguousarray(other(m), np.int32)
    hits = join(p[0], o[0], triples, ref["score"] + UP)
    proposals = priority(m, k, 0, task[0], p[0], o[0], hits)
    proposals = proposals[np.argsort(-proposals[:, 12], kind="stable")]
    matched = np.flatnonzero((proposals[:, 1:9] == row[0, 1:9]).all(axis=1))
    assert len(matched) == 1
    args, meta = prepare(m.g, task, proposals[matched], 6200)
    stats, vectors = solve(args, 0.102, TRUST, LIMIT, 13)
    found = False
    for _, pose in decode(meta, stats, vectors):
        delta = rel(pose) - rel(grid)
        delta[8, 2] = 0
        found |= not delta.any()
    return {
        "path": ref["path"],
        "rank": int(matched[0] + 1),
        "proposed": len(proposals),
        "nodes": int(stats[0, 0]),
        "leaves": len(vectors),
        "matched": found,
    }


def compare(k):
    previous = np.load(RUNS / f"r49c_supports/tasks{k}.npy")[:, :9].astype(np.int32)
    rows = np.vstack(
        [np.load(RUNS / f"r51c_s{5121 + 2 * k + i}/tasks.npy")[:, :9] for i in (0, 1)]
    ).astype(np.int32)

    def keys(a):
        return np.ascontiguousarray(a).view(np.dtype((np.void, 36))).ravel()

    assert len(np.unique(keys(rows))) == len(rows)
    return {
        "branch": k,
        "saved": len(rows),
        "overlap_with_round49": len(np.intersect1d(keys(rows), keys(previous))),
    }


def main(out):
    items = json.loads(ONE.read_bytes())
    files = [
        ONE,
        HERE / "complete51.py",
        HERE / "scan51.py",
        HERE / "replay51.py",
        *[Path(x["reference"]["path"]) for x in items],
        *[RUNS / f"r51c_s{i}/tasks.npy" for i in range(5121, 5125)],
        *[RUNS / f"r49c_supports/tasks{k}.npy" for k in (0, 1)],
    ]
    declare(
        out,
        "Round 51 B end-to-end controls and frozen proposal identity check",
        "All seven measured support grids survive the narrow joins and the production D window.",
        [*SOURCES, *files],
        40,
        window=0.102,
        offset=13,
    )
    start, cpu = time.monotonic(), time.process_time()
    cases = []
    for k in (0, 1):
        m = Triangles(model(k), k)
        for item in items:
            if item["reference"]["branch"] == k:
                cases.append(recover(m, k, item))
    report = {
        "cases": cases,
        "sets": [compare(k) for k in (0, 1)],
        "cpu_s": time.process_time() - cpu,
        "wall_s": time.monotonic() - start,
    }
    write_report(out / "result.json", report)
    print(report)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=RUNS / "r51b_replay")
    main(ap.parse_args().out)
