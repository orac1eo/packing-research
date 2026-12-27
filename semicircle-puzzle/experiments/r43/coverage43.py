"""Audit the matched pilots and tilt coverage from the archived integer keys."""

import json
from hashlib import sha256
from pathlib import Path

import numpy as np

RUNS = Path("experiments/runs")


def array(tag: str, name: str) -> np.ndarray:
    folder = RUNS / f"r43{tag}"
    path = folder / f"{name}.npy"
    result = json.loads((folder / "result.json").read_bytes())
    assert sha256(path.read_bytes()).hexdigest() == result[f"{name}_sha256"]
    return np.load(path)


def check_branch(branch: int) -> None:
    tag = f"d_filter{branch}"
    rows = array(tag, "rows")
    rank = array(tag, "rank")
    assert len(np.unique(rows[:, :10], axis=0)) == len(rows)
    keys = np.arange(6 * len(rows))
    np.testing.assert_array_equal(np.sort(rank), keys)
    narrow = array(f"d_s{4311 + branch}", "visited")
    if branch == 1:
        narrow = np.concatenate((narrow, array("d_suffix", "visited")))
    np.testing.assert_array_equal(np.sort(narrow), keys)
    wide = array(f"d_s{4313 + branch}", "visited")
    assert len(np.unique(wide)) == len(wide)
    assert np.isin(wide, keys).all()
    print(branch, len(rows), int(sum(rows[:, 10] > 2)), len(narrow), len(wide))


if __name__ == "__main__":
    one, two = (array(f"a_s{seed}", "visited") for seed in (4301, 4302))
    common = min(len(one), len(two))
    np.testing.assert_array_equal(one[:common], two[:common])
    print("Matched tasks", common)
    print("Branch, cores, outside, narrow, wide")
    for branch in range(2):
        check_branch(branch)
