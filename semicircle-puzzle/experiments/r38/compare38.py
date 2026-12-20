"""Compare the two screens on identical small samples and archived rejections."""

import json
import time
from pathlib import Path

import numpy as np
from _ledger import now_utc
from curved import CPP, DATA, Curved
from geometric import check_angles
from grid36 import BEST, LEADER
from paired import RUNS, SOURCE, Paired, sha256_file, write_report

from semipack.geometry import min_enclosing_circle


def screen(g, anchor, cutoff):
    points = {}
    nodes = 0
    for _, n, h, trials in g.candidates(anchor, cutoff, 0.080, 140000, 2, 1100):
        nodes += n
        if h >= 512 or n >= 140000:
            raise ValueError("Incomplete test")
        for p in trials:
            q, _, _ = check_angles(p, g.model.pairs)
            r = min_enclosing_circle(p[:, :2], p[:, 2])[2]
            points[p.tobytes()] = (q is not None, r)
    return points, nodes


def main():
    out = RUNS / "r38a_compare"
    start, cpu = time.perf_counter(), time.process_time()
    out.mkdir()
    files = sorted(RUNS.glob("r37b_s*/search.json"))
    write_report(
        out / "manifest.json",
        {
            "started": now_utc(),
            "method": "Matched leaf comparison",
            "hypothesis": "The curved screen removes previously observed false positives.",
            "budget_cpu_s": 75,
            "inputs": {
                str(p): sha256_file(p)
                for p in [*files, CPP, DATA, SOURCE, Path("experiments/r38/compare38.py")]
            },
        },
    )
    indices = {175, 6898, 10778}
    for f in files:
        indices.update(row["index"] for row in json.loads(f.read_bytes())["nearest"] if row)
    anchors = np.load(SOURCE)
    records = []
    for k in [0, 1]:
        old = Paired(k)
        new = Curved(k, 470)
        old.pad = new.pad.copy()
        totals = np.zeros(2, dtype=int)
        for index in [*range(96), *sorted(indices), 2044, 41233]:
            cutoff = {2044: 2.948526951268147, 41233: BEST + 1e-9}.get(index, LEADER + 4e-10)
            hits, n = screen(old, anchors[index], cutoff)
            keep, m = screen(new, anchors[index], cutoff)
            totals += [n, m]
            if hits or keep:
                records.append(
                    {
                        "graph": k,
                        "index": index,
                        "linear": len(hits),
                        "curved": len(keep),
                        "added": len(keep.keys() - hits.keys()),
                        "dropped": len(hits.keys() - keep.keys()),
                        "accepted_linear": sum(v[0] for v in hits.values()),
                        "accepted_curved": sum(v[0] for v in keep.values()),
                        "smaller_valid": sum(v[0] and v[1] < BEST - 1e-10 for v in keep.values()),
                    }
                )
        print(k, totals)
    print(records)
    write_report(
        out / "result.json",
        {
            "records": records,
            "indices": sorted(indices),
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.perf_counter() - start,
        },
    )


if __name__ == "__main__":
    main()
