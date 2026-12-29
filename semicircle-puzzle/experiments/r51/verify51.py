"""Reconstruct the archived wall triples and sections from their saved grid integers."""

import argparse
import json
from pathlib import Path

import numpy as np
from arcs51 import H, W
from complete51 import validate_rows
from paired import RUNS
from pilot41 import SUPPORT, input_bank
from runner50 import batches
from verify49 import geometry, verify


def read(path):
    return json.loads(path.read_bytes())


def check_scan(seed):
    src = RUNS / f"r51c_s{seed}"
    spec = read(src / "manifest.json")
    data = read(src / "result.json")
    for path, digest in spec["inputs"].items():
        verify(Path(path), digest)
    verify(src / "tasks.npy", data["tasks_sha256"])
    verify(src / "counts.npy", data["counts_sha256"])
    counts = np.load(src / "counts.npy")
    assert data["hits"] == counts.sum() and data["cores"] == len(counts)
    assert data["cores_with_hits"] == np.count_nonzero(counts)
    k, parity = divmod(seed - 5121, 2)
    assert (data["branch"], data["parity"]) == (k, parity)
    rows = np.load(src / "tasks.npy")
    validate_rows(rows, parity)
    ids = rows[:, 0].astype(int)
    assert (ids >= 0).all() and (ids < 2 * len(counts)).all()
    assert np.all((rows[:, 1] >= 0) & (rows[:, 1] < 6))
    assert np.all(np.bincount(ids // 2, minlength=len(counts)) <= 6 * counts)
    assert len(rows) == data["saved"] and len(np.unique(ids)) == data["represented"]
    assert np.all((rows[:, 9] >= H * 1e6 - W - 1e-9) & (rows[:, 9] <= H * 1e6))
    bank = np.load(input_bank(k))
    error = geometry(rows, bank)
    return (
        rows,
        bank,
        {
            "seed": seed,
            "max_error_steps": error,
            "saved": len(rows),
            "physical_below_leader": int((rows[:, 9] < SUPPORT * 1e6).sum()),
        },
    )


def check_completion(seed, rows, bank):
    out = RUNS / f"r51d_s{seed + 10}"
    data = read(out / "result.json")
    verify(out / "visited.npy", data["visited_sha256"])
    ids = np.load(out / "visited.npy")
    order = np.concatenate(list(batches(rows, bank, np.arange(len(rows)), True)))
    np.testing.assert_array_equal(ids, order[: len(ids)])
    assert len(np.unique(ids)) == len(ids) == data["counts"]["tasks"]
    assert len(ids) + data["remaining"] == len(rows)
    tail = RUNS / f"r51d_tail{seed + 10}"
    more = read(tail / "result.json")
    verify(tail / "visited.npy", more["visited_sha256"])
    extra = np.load(tail / "visited.npy")
    assert len(extra) == more["counts"]["tasks"]
    ids = np.concatenate((ids, extra))
    np.testing.assert_array_equal(ids, order[: len(ids)])
    assert len(ids) == len(np.unique(ids))
    return {
        "visited": len(ids),
        "visited_physical_below_leader": int((rows[ids, 9] < SUPPORT * 1e6).sum()),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--scans-only", action="store_true")
    args = parser.parse_args()
    for seed in range(5121, 5125):
        rows, bank, record = check_scan(seed)
        if not args.scans_only:
            record.update(check_completion(seed, rows, bank))
        print(json.dumps(record))


if __name__ == "__main__":
    main()
