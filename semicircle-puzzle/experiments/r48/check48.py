"""Verify displaced centers, invariant constraints, and matched archive recovery."""

import json
import time

import numpy as np
from _ledger import now_utc
from audit45 import encode, pose, task_for
from batch41 import CAP, CPP, complete, frames, prepare, solve
from bench46 import PRIOR
from caps48 import BATCH_CORES, FILES, HERE, RUNS, bundles, config, shell
from paired import sha256_file, write_report
from pilot41 import schedule
from priority41 import OUT as RANK
from priority41 import input_bank
from tail45 import configure
from windows48 import model

OUT = RUNS / "r48d_check"


def central(cfg):
    g = model(cfg)(cfg["branch"], cfg["spread"], cfg["trust"])
    configure(g, cfg)
    return g


def invariants(args, v):
    r, z, grad, room, modes, _ = args
    residual = r @ v - z
    slack = room - np.einsum("bi,bij->bj", residual, grad)
    # The wall triple order depends on the ball center.
    slack[:, 30:] = np.sort(slack[:, 30:], axis=1)
    xy = modes[:, -1] + np.einsum("bi,bij->bj", residual, modes[:, :-1])
    return np.column_stack((slack, xy))


def replay(case, g, ref, cfg):
    grid = pose(HERE.parents[1] / case["path"])
    task = task_for(g, grid)
    target = case["score"] + 1e-9
    ref.last = g.last = None
    base, single = prepare(ref, task, target, 0)
    args, meta = prepare(g, np.repeat(task, len(g.rows), axis=0), target, 0)
    v, _ = encode(single, grid)
    np.testing.assert_array_equal(meta[1], single[1])
    _, _, m = frames(g, task)
    q = np.linalg.qr(g.fit @ m[0] @ meta[1][0])[0]
    expected = -cfg["shift"] * (g.directions @ g.projection.T) @ q[:41]
    np.testing.assert_allclose(args[1] - base[1], expected, rtol=1e-9, atol=1e-12)
    errors = abs(invariants(args, v) - invariants(base, v))
    if np.max(errors) > 1e-7:
        raise ArithmeticError("The same pose has different slacks.")
    results = []
    for arrays in [base, args]:
        stats, hits = solve(arrays, cfg["limit"], cfg["radius"], cfg["trust"], cfg["prefix_offset"])
        results.append(
            {
                "nodes": int(stats[:, 0].sum()),
                "leaves": len(hits),
                "caps": int(((stats[:, 0] >= cfg["limit"]) | (stats[:, 1] >= CAP)).sum()),
                "matches": int(((hits == v).all(axis=1)).sum()),
                "minimum_norm": float(np.linalg.norm(arrays[0] @ v - arrays[1], axis=1).min()),
            }
        )
    return {"path": case["path"], "error": float(errors.max()), "results": results}


def timing(g, ref, cfg, k):
    bank = np.load(input_bank(k))
    rank = np.load(RANK / f"tasks{k}.npy")
    tasks, _ = next(schedule(bank, rank[:192], cfg))
    g.last = ref.last = None
    t = time.process_time()
    stats, _ = complete(ref, tasks, cfg)
    before = {"cpu_s": time.process_time() - t, "nodes": int(stats[:, 0].sum())}
    t = time.process_time()
    nodes = 0
    for i in range(0, len(tasks), BATCH_CORES):
        stats, _ = bundles(g, tasks[i : i + BATCH_CORES], cfg)
        nodes += int(stats[:, :, 0].sum())
    return {
        "branch": k,
        "tasks": len(tasks),
        "single": before,
        "bundle": {"cpu_s": time.process_time() - t, "nodes": nodes},
    }


def main():
    start, cpu = time.monotonic(), time.process_time()
    cases = json.loads(PRIOR.read_bytes())["records"]
    sources = [
        *FILES,
        HERE / "caps48.py",
        HERE / "check48.py",
        PRIOR,
        CPP,
        CPP.parent / "batch41.py",
        *[HERE.parents[1] / case["path"] for case in cases],
        *[input_bank(k) for k in (0, 1)],
        *[RANK / f"tasks{k}.npy" for k in (0, 1)],
    ]
    OUT.mkdir()
    write_report(
        OUT / "manifest.json",
        {
            "started": now_utc(),
            "method": "QR shift identities and equal-radius recovery",
            "hypothesis": "The union of displaced windows recovers archived layouts lost by a centered ball of the same radius.",
            "budget_cpu_s": 150,
            "seeds": [4801, 4802],
            "inputs": {str(p): sha256_file(p) for p in sources},
        },
    )
    records, times = [], []
    for k in (0, 1):
        cfg = config(4801 + k)
        g, ref = shell(cfg), central(cfg)
        for case in cases:
            if case["branch"] == k:
                records.append(replay(case, g, ref, cfg))
        times.append(timing(g, ref, cfg, k))
        if time.process_time() - cpu > 134:
            break
    write_report(
        OUT / "result.json",
        {
            "records": records,
            "times": times,
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.monotonic() - start,
        },
    )
    print(
        len(records),
        [sum(x["results"][j]["matches"] > 0 for x in records) for j in (0, 1)],
        max(x["error"] for x in records),
    )


if __name__ == "__main__":
    main()
