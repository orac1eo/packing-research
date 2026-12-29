"""Reconstruct the exact proposal complements and compare to the previous search."""

import time

import numpy as np
from _ledger import now_utc
from fixed49 import HERE, OLD, OUT, RUNS, missing
from paired import sha256_file, write_report

RESULT = RUNS / "r49d_partition"


def coverage(k):
    size = len(np.load(OUT / f"tasks{k}.npy", mmap_mode="r"))
    available = missing(size, np.load(OLD), k)
    visited = np.load(RUNS / f"r49b_s{4911 + k}/visited.npy")
    if len(np.unique(visited)) != len(visited) or not np.isin(visited, available).all():
        raise ValueError("Duplicated or out-of-range visit")
    rest = np.setdiff1d(available, visited)
    dest = RESULT / f"remaining{k}.npy"
    np.save(dest, rest)
    return {
        "branch": k,
        "size": size,
        "round48": size - len(available),
        "round49": len(visited),
        "unvisited": len(rest),
        "sha256": sha256_file(dest),
    }


def main():
    RESULT.mkdir()
    start, cpu = time.monotonic(), time.process_time()
    files = [
        HERE / "coverage49.py",
        HERE / "fixed49.py",
        OLD,
        *[RUNS / f"r49b_s{4911 + k}/visited.npy" for k in (0, 1)],
        *[OUT / f"tasks{k}.npy" for k in (0, 1)],
    ]
    write_report(
        RESULT / "manifest.json",
        {
            "started": now_utc(),
            "budget_cpu_s": 12,
            "method": "Branch-specific integer proposal complements",
            "hypothesis": "The two timed 29-variable passes have no duplicates and cover the saved proposals.",
            "inputs": {str(p): sha256_file(p) for p in files},
        },
    )
    records = [coverage(k) for k in (0, 1)]
    write_report(
        RESULT / "result.json",
        {
            "records": records,
            "wall_s": time.monotonic() - start,
            "cpu_s": time.process_time() - cpu,
        },
    )
    print(records)


if __name__ == "__main__":
    main()
