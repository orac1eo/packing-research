"""Compare warm searches on the same ordered tasks, including positive controls."""

import hashlib
import time
from pathlib import Path

import numpy as np
from _ledger import now_utc
from batch41 import CPP, complete, decode, prepare, solve
from curved import CPP as OLD
from curved import solve as scalar
from paired import RUNS, sha256_file, write_report
from pilot40 import Shell, config
from priority41 import HERE, input_bank


def workload(k):
    pool = np.load(input_bank(k))
    ranked = pool[:14000]
    subset = ranked[np.argsort(ranked[:, 0], kind="stable")[4000:4159]]
    control = pool[36918 if k else 1773]
    return np.vstack((subset, control))


def expand(pool):
    tasks = np.repeat(pool, 2, axis=0)
    tasks[:, 10] = np.arange(len(tasks)) % 2
    return tasks


def reference(g, pool, cfg):
    stats = []
    trials = []
    for row in pool:
        for _, n, h, poses in g.candidates(
            row[:10], cfg["target"], cfg["radius"], cfg["limit"], 2, cfg["reuse"]
        ):
            trials.extend((len(stats), p) for p in poses)
            stats.append((n, h))
    return np.array(stats), trials


def kernels(args, cfg, fast):
    params = cfg["limit"], cfg["radius"], cfg["trust"]
    if fast:
        return solve(args, *params)
    stats = []
    hits = []
    for r, z, grad, room, motion in zip(*args[:5], strict=True):
        out, n = scalar(r, z, grad.T, room, motion, args[5], *params)
        stats.append((n, len(out)))
        hits.append(out)
    return np.array(stats), np.vstack(hits)


def fingerprint(stats, trials):
    coordinates = np.array([[i, *np.rint(p.ravel() * 1e6)] for i, p in trials], dtype=np.int64)
    return hashlib.sha256(stats.astype(np.int64).tobytes() + coordinates.tobytes()).hexdigest()


def main():
    out = RUNS / "r41b_compare"
    out.mkdir()
    files = [
        CPP,
        OLD,
        HERE / "batch41.py",
        HERE / "bench41.py",
        input_bank(0),
        input_bank(1),
        Path("experiments/r40/pilot40.py"),
        Path("experiments/r38/curved.py"),
    ]
    write_report(
        out / "manifest.json",
        {
            "started": now_utc(),
            "method": "Five alternating warm comparisons",
            "hypothesis": "Batching more than doubles wall throughput with identical nodes and printed leaves.",
            "budget_cpu_s": 140,
            "inputs": {str(f): sha256_file(f) for f in files},
        },
    )
    start, cpu = time.perf_counter(), time.process_time()
    cases = []
    for k in (0, 1):
        pool = workload(k)
        tasks = expand(pool)
        cfg = config(4001 + k)
        if k == 0:
            cfg["target"] = 2.948526951268147
        g = Shell(k, 390, 1150)
        g.pad[:] = cfg["pad"]
        g.pad[g.fixed_pairs] = 0.00035
        args, meta = prepare(g, tasks, cfg["target"], cfg["reuse"])
        ref = None
        for round_id in range(6):
            for fast in (False, True):
                for part in ("search", "kernel"):
                    g.last = None
                    a, b = time.perf_counter(), time.process_time()
                    if part == "search":
                        stats, trials = complete(g, tasks, cfg) if fast else reference(g, pool, cfg)
                    else:
                        stats, hits = kernels(args, cfg, fast)
                    wall, used = time.perf_counter() - a, time.process_time() - b
                    if part == "kernel":
                        trials = decode(meta, stats, hits)
                    key = fingerprint(stats, trials)
                    if ref is None:
                        ref = key
                    if (
                        not len(trials)
                        or key != ref
                        or stats[:, 0].max() >= cfg["limit"]
                        or stats[:, 1].max() >= 512
                    ):
                        raise ValueError((k, part, fast, stats.sum(axis=0), len(trials), key, ref))
                    if round_id:
                        cases.append(
                            {
                                "branch": k,
                                "repeat": round_id,
                                "batched": fast,
                                "component": part,
                                "wall": wall,
                                "cpu": used,
                                "tasks": len(tasks),
                                "nodes": int(stats[:, 0].sum()),
                                "leaves": len(trials),
                                "digest": key,
                            }
                        )
        print(k, stats.sum(axis=0), flush=True)
    for part in ("search", "kernel"):
        for fast in (False, True):
            samples = [
                sum(
                    r["wall"]
                    for r in cases
                    if r["repeat"] == i and r["batched"] == fast and r["component"] == part
                )
                for i in range(1, 6)
            ]
            print(part, fast, samples, np.median(samples))
    write_report(
        out / "result.json",
        {"cases": cases, "cpu_s": time.process_time() - cpu, "wall_s": time.perf_counter() - start},
    )


if __name__ == "__main__":
    main()
