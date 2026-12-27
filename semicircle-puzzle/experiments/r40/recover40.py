"""Matched recovery on archived integer grids near their own validated score."""

import json
import time

import numpy as np
from _ledger import now_utc
from control import ALT, rel
from paired import CORE, RUNS, sha256_file, write_report
from pilot40 import HERE, Shell, config
from wide40 import settings


def controls():
    found = {}
    for log in sorted(RUNS.glob("r15*_s*/grid.jsonl")):
        for line in log.read_text().splitlines():
            record = json.loads(line)
            if record["valid"]:
                found[record["anchor"]] = (
                    1,
                    log.parent / "incumbents" / record["file"],
                    record["score"],
                )
    return [*found.values(), (0, ALT, 2.948526950268147)]


def replay(g, cfg, p, score):
    grid = rel(p)
    anchor = np.r_[grid[1, 2], grid[CORE, :2].ravel(), grid[9, 2]]
    nodes = leaves = matches = 0
    for _, n, h, poses in g.candidates(anchor, score + 1e-9, cfg["radius"], cfg["limit"], 2, 0):
        nodes += n
        leaves += h
        for pose in poses:
            delta = rel(pose) - grid
            if abs(delta[8, 2]) <= 3:
                delta[8, 2] = 0
            matches += int(not np.any(delta))
    return {"nodes": nodes, "leaves": leaves, "matches": matches}


def main():
    cases = controls()
    out = RUNS / "r40d_recovery"
    out.mkdir()
    start, cpu = time.perf_counter(), time.process_time()
    write_report(
        out / "manifest.json",
        {
            "started": now_utc(),
            "budget_cpu_s": 90,
            "method": "Conditional shell replay at printed radius plus one nanounit",
            "hypothesis": "The wider window recovers all six old grids at their own score.",
            "inputs": {
                str(p): sha256_file(p)
                for p in [
                    HERE / "recover40.py",
                    HERE / "pilot40.py",
                    HERE / "wide40.py",
                    *[p for _, p, _ in cases],
                ]
            },
        },
    )
    records = []
    for k in (0, 1):
        for cfg in (config(4001 + k), settings(4011 + k)):
            g = Shell(k, cfg["spread"], cfg["trust"])
            g.pad[:] = cfg["pad"]
            g.pad[g.fixed_pairs] = 0.00035
            for branch, path, score in cases:
                if branch != k:
                    continue
                p = np.array(
                    [[r[i] for i in ("x", "y", "theta")] for r in json.loads(path.read_bytes())]
                )
                obs = replay(g, cfg, p, score)
                records.append({"seed": cfg["seed"], "path": str(path), "score": score, **obs})
                print(records[-1], flush=True)
    write_report(
        out / "result.json",
        {
            "records": records,
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.perf_counter() - start,
        },
    )


if __name__ == "__main__":
    main()
