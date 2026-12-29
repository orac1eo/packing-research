"""Finish both support lists and test a narrow physical radius band."""

import argparse
import time
from collections import Counter
from pathlib import Path

import control48
import control49
import numpy as np
import section48
import section49
from batch41 import CPP
from fixed49 import missing
from paired import RUNS, sha256_file, write_report
from partition46 import Triangles
from pilot41 import BASE, BEST, SUPPORT, Shell, begin, input_bank, try_pose, verify
from support48 import ARC, sweep

HERE = Path("experiments/r50")
PREVIOUS = RUNS / "r49c_pilot/visited.npy"
WIDTH = 2e-6
MARGIN = 5e-13
SOURCES = [
    HERE / "runner50.py",
    CPP,
    ARC,
    HERE.parent / "r49/fixed49.py",
    *[
        HERE.parent / f"r{r}{arm}" / f"{part}{r}.py"
        for r, arm in ((48, "b"), (49, "c"))
        for part in ("support", "control", "section")
    ],
    *[CPP.parent / f"{part}41.py" for part in ("batch", "pilot", "priority")],
]


def settings(seed: int) -> dict:
    arm = (seed - 5001) // 10
    return {
        "seed": seed,
        "branch": (seed - 5001) % 2,
        "arm": "abc"[arm],
        "budget_s": (670, 810, 850)[arm],
        "width": WIDTH if arm == 2 else None,
        "support_target": SUPPORT,
        "margin": MARGIN if arm == 2 else None,
        "window": (0.094, 0.097, 0.103)[arm],
        "offset": (8, 12, 11)[arm],
        "limit": (250000, 180000, 350000)[arm],
        "reuse": (4500, 6200, 2900)[arm],
    }


def inputs(k, arm):
    if arm == "a":
        return [RUNS / f"r48b_corrected/tasks{k}.npy", RUNS / f"r49d_partition/remaining{k}.npy"]
    if arm == "b":
        return [RUNS / f"r49c_supports/tasks{k}.npy", PREVIOUS]
    return []


def proposals(bank, k, deadline):
    m = Triangles(Shell(k), k)
    scanned = 0
    samples = []
    for i in range(0, len(bank), 2400):
        if time.monotonic() > deadline:
            break
        group = bank[i : i + 2400]
        ids, triples, hits, d, _ = sweep(m, group, SUPPORT + MARGIN, WIDTH)
        scanned += len(group)
        if len(ids):
            samples.append(
                np.column_stack(
                    (
                        ids + i,
                        np.zeros(len(ids)),
                        triples,
                        hits,
                        np.zeros(len(ids)),
                        d,
                        np.zeros(len(ids)),
                    )
                )
            )
    raw = np.vstack(samples) if samples else np.empty((0, 13))
    rows = np.repeat(raw, 6, axis=0)
    rows[:, 1] = np.arange(len(rows)) % 6
    return rows, scanned


def batches(rows, bank, order, paired):
    for start in range(0, len(order), 12000):
        block = order[start : start + 12000]
        codes = rows[block, 4].astype(int)
        if paired:
            codes += 16 * rows[block, 3].astype(int)
        for identity in np.unique(codes):
            ids = block[codes == identity]
            angle = bank[rows[ids, 0].astype(int), 0]
            ids = ids[np.argsort(angle, kind="stable")]
            for j in range(0, len(ids), 128):
                yield ids[j : j + 128]


def run(out, cfg):
    k, arm = cfg["branch"], cfg["arm"]
    paired = arm == "b"
    engine = section49 if paired else section48
    control = control49 if paired else control48
    files = inputs(k, arm)
    method = {
        "a": "Remaining 29-dimensional sections",
        "b": "Remaining 27-dimensional sections",
        "c": "All six tilts at high-resolution two-fixed arc hits",
    }[arm]
    begin(
        out,
        BASE,
        cfg,
        method,
        "A prescribed support section yields a new printed improvement.",
        [*SOURCES, input_bank(k), *files],
    )
    t, cpu = time.monotonic(), time.process_time()
    deadline = t + cfg["budget_s"] - 6
    bank = np.load(input_bank(k))
    if arm == "c":
        rows, scanned = proposals(bank, k, deadline)
        np.save(out / "proposals.npy", rows)
        order = np.arange(len(rows))
    else:
        rows = np.load(files[0])
        old = np.load(files[1])
        order = missing(len(rows), old, k) if paired else old
        scanned = None
    g = control.model(k)
    if arm == "c":
        g.pad[:] = 0.009
        g.pad[g.fixed_pairs] = 0.0016
    counts = Counter()
    state = {
        "best_official_radius": BEST,
        "source_official_radius": BEST,
        "nearest": None,
        "counts": counts,
        "proposals": len(order),
        "scanned_cores": scanned,
        "setup_wall_s": time.monotonic() - t,
    }
    visited = []
    with (out / "grid.jsonl").open("w") as log:
        for ids in batches(rows, bank, order, paired):
            if time.monotonic() > deadline:
                break
            data = rows[ids]
            tasks = bank[data[:, 0].astype(int)].copy()
            tasks[:, 10] = data[:, 1]
            args, meta = engine.prepare(g, tasks, data, cfg["reuse"])
            stats, hits = engine.solve(
                args, cfg["window"], control.TRUST, cfg["limit"], cfg["offset"]
            )
            visited.append(ids)
            counts.update(
                tasks=len(ids),
                nodes=int(stats[:, 0].sum()),
                leaves=len(hits),
                caps=int(((stats[:, 0] >= cfg["limit"]) | (stats[:, 1] >= engine.CAP)).sum()),
            )
            for j, p in engine.decode(meta, stats, hits):
                try_pose(g, p, tasks[j], ids[j], state, log, out)
            if len(visited) % 20 == 1 or len(hits):
                write_report(out / "progress.json", state)
    actual = np.concatenate(visited) if visited else np.array([], dtype=int)
    assert len(np.unique(actual)) == len(actual) and np.isin(actual, order).all()
    np.save(out / "visited.npy", actual)
    if arm == "c":
        state["proposals_sha256"] = sha256_file(out / "proposals.npy")
    state.update(
        search_wall_s=time.monotonic() - t,
        search_cpu_s=time.process_time() - cpu,
        remaining=len(order) - len(actual),
        visited_sha256=sha256_file(out / "visited.npy"),
    )
    write_report(out / "search.json", state)
    write_report(out / "result.json", verify(out, state))
    print(cfg["seed"], counts, state["remaining"])


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("seed", type=int, choices=(5001, 5002, 5011, 5012, 5021, 5022))
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    cfg = settings(args.seed)
    run(args.out or RUNS / f"r50{cfg['arm']}_s{args.seed}", cfg)
