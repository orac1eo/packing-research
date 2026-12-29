"""Resume a timed D prefix without revisiting previously solved sections."""

import argparse
from pathlib import Path

import complete51
import numpy as np
from paired import RUNS
from runner50 import batches


def resume(seed: int, wall: int, out: Path) -> None:
    prior = RUNS / f"r51d_s{seed}/visited.npy"
    visited = np.load(prior)

    def remaining(rows, bank, order, paired):
        offset = 0
        for ids in batches(rows, bank, order, paired):
            if offset < len(visited):
                np.testing.assert_array_equal(visited[offset : offset + len(ids)], ids)
                offset += len(ids)
            else:
                yield ids
        assert offset == len(visited)

    complete51.batches = remaining
    complete51.SOURCES.extend([Path("experiments/r51/resume51.py"), prior])
    complete51.run(out, seed, wall)
    extra = np.load(out / "visited.npy")
    assert not np.intersect1d(visited, extra).size


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("seed", type=int, choices=range(5131, 5135))
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    resume(args.seed, 78, args.out or RUNS / f"r51d_tail{args.seed}")
