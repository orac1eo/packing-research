"""Enumerate projected low-price cores for every principal angle of body 1."""

import argparse
import time

import numpy as np
from _ledger import now_utc
from domains43 import CPP, HERE, polytope, scan, turn
from paired import RUNS, sha256_file, write_report
from pilot41 import Shell, input_bank
from priority41 import SUPPORT

LIMIT = 0.165
PAD = 0.0015
SPAN = 5000


def manifest(out, method, hypothesis, budget, files, **extra):
    out.mkdir()
    write_report(
        out / "manifest.json",
        {
            "started": now_utc(),
            "method": method,
            "hypothesis": hypothesis,
            "budget_cpu_s": budget,
            "inputs": {str(f): sha256_file(f) for f in files},
            **extra,
        },
    )


def main(branch: int):
    out = RUNS / f"r43c_scan{branch}"
    manifest(
        out,
        "Rotating simplex projection",
        "Fixed offset limits omit low-loss assignments even among the cheapest cores.",
        95,
        [CPP, HERE / "domains43.py", HERE / "scan43.py", input_bank(branch)],
        cap=LIMIT,
        pad=PAD,
        branch=branch,
        span=SPAN,
        target=SUPPORT,
    )
    start, cpu = time.perf_counter(), time.process_time()
    g = Shell(branch)
    raw, v = polytope(g, LIMIT, PAD)
    write_report(out / "simplex.json", {"raw": raw.tolist(), "vertices": v.tolist()})
    nodes = np.zeros(9, dtype=np.int64)
    results = []
    pos = -3141592
    while pos < 3141593 and time.process_time() - cpu < 91:
        end = min(pos + SPAN, 3141593)
        block, counts = scan(raw, v, pos, end)
        nodes += counts
        results.append(block)
        pos = end
        if len(results) in (1, 10, 50) or len(results) % 200 == 0:
            print(branch, pos, len(block), nodes, time.process_time() - cpu, flush=True)
    data = np.vstack(results)
    path = out / "projected.npy"
    np.save(path, data)
    rotated = turn(v, 0)
    result = {
        "branch": branch,
        "first": -3141592,
        "end_exclusive": pos,
        "bins": len(results),
        "nodes": nodes.tolist(),
        "candidates": len(data),
        "sha256": sha256_file(path),
        "max_displacement": np.linalg.norm(rotated[:, :8].reshape(-1, 4, 2), axis=2)
        .max(axis=0)
        .tolist(),
        "max_angle9": float(abs(v[:, 8]).max()),
        "cpu_s": time.process_time() - cpu,
        "wall_s": time.perf_counter() - start,
    }
    write_report(out / "result.json", result)
    print(result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("branch", type=int, choices=[0, 1])
    main(parser.parse_args().branch)
