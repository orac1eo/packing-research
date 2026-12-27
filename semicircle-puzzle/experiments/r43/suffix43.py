"""Compare coverage against the ranked list and check the unvisited narrow suffix."""

import numpy as np
from domains43 import HERE
from pilot41 import RUNS, run, sha256_file
from pilot43 import config

OUT = RUNS / "r43d_suffix"
SOURCE = RUNS / "r43d_s4312/visited.npy"
BANK = RUNS / "r43d_filter1"


def remaining(rank, bank, cfg):
    previous = np.load(SOURCE)
    assert len(np.unique(previous)) == len(previous)
    assert len(np.unique(rank)) == len(rank) == 6 * len(bank)
    suffix = rank[~np.isin(rank, previous)]
    assert len(suffix) == cfg["missing"] == len(rank) - len(previous)
    return suffix


if __name__ == "__main__":
    cfg = config(4312)
    cfg.update(
        method="Compare scheduled and visited keys with a fresh basis",
        hypothesis="The unseen suffix also produces no qualifying vectors under the narrow settings.",
        budget_s=44,
        visited_hash=sha256_file(SOURCE),
        missing=len(np.load(BANK / "rank.npy")) - len(np.load(SOURCE)),
    )
    run(
        OUT,
        cfg,
        extra=[SOURCE, HERE / "suffix43.py", HERE / "pilot43.py"],
        selector=remaining,
        schedule_files=(BANK / "rows.npy", BANK / "rank.npy"),
    )
