"""Count realized branch visits, respecting both band overlap and earlier visits."""

import time

import numpy as np
from _ledger import now_utc
from exposure47 import RADIAL, files
from paired import RUNS, sha256_file, write_report
from pilot47 import HERE, band_files

OUT = RUNS / "r47d_visits"


def count(k: int) -> dict:
    groups = files(k, True)
    radial = np.load(RADIAL)
    a, d = (np.load(groups[key][0]) for key in ("A", "D"))
    earlier = np.concatenate(
        [np.load(p) for group in ("previous", "other", "narrow41") for p in groups[group]]
        + [radial[radial[:, 0] == k, 1]]
    )
    narrow, broad = [np.load(p) for p in band_files(k)]
    targeted = np.union1d(narrow, broad) // 6
    assert np.isin(a // 6, targeted).all()
    assert not np.isin(d // 6, targeted).any()
    assert not np.isin(d, np.concatenate([np.load(p) for p in groups["previous"]])).any()
    both = np.r_[a, d]
    assert len(np.unique(both)) == len(both)
    counts = [
        int(np.isin(a, narrow).sum()),
        int(np.isin(a, np.setdiff1d(broad, narrow)).sum()),
        int((a % 6 != 0).sum()),
    ]
    assert sum(counts) == len(a)
    return {
        "branch": k,
        "A": len(a),
        "narrow": counts[0],
        "broad_only": counts[1],
        "later_tilt": counts[2],
        "D": len(d),
        "outside_earlier": int((~np.isin(both, earlier)).sum()),
        "outside_previous": int(
            (~np.isin(both, np.concatenate([np.load(p) for p in groups["previous"]]))).sum()
        ),
    }


def main():
    start, cpu = time.monotonic(), time.process_time()
    sources = [RADIAL, HERE / "counts47.py", HERE / "exposure47.py"]
    for k in (0, 1):
        sources.extend(band_files(k))
        sources.extend(p for group in files(k, True).values() for p in group)
    OUT.mkdir()
    write_report(
        OUT / "manifest.json",
        {
            "started": now_utc(),
            "budget_cpu_s": 7,
            "method": "Exact integer task identifiers and band membership",
            "hypothesis": "The realized support and broad searches visit disjoint tasks.",
            "inputs": {str(p): sha256_file(p) for p in sources},
        },
    )
    results = [count(k) for k in (0, 1)]
    write_report(
        OUT / "result.json",
        {
            "records": results,
            "wall_s": time.monotonic() - start,
            "cpu_s": time.process_time() - cpu,
        },
    )
    print(results)


if __name__ == "__main__":
    main()
