"""Test every joint one-step repair after each rotation of the center lattice."""

import argparse
import time
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np
from _ledger import now_utc
from conflicts import BASE, BEST, TARGET, write_report
from pilot import THREAD_ENV, begin, checkpoint, verify
from r12_search import make_model
from repair import DELTAS, masks, projections, solve
from turns import centered, inputs


def main(out: Path):
    paths = inputs()
    files = [
        *paths,
        *(
            Path("experiments") / f
            for f in (
                "r32/local32.py",
                "r32/turns.py",
                "r24/repair.py",
                "r16_box.py",
                "r31/slack.py",
            )
        ),
    ]
    cfg = {
        "seed": 3200,
        "budget_s": 120,
        "threads": THREAD_ENV,
        "created_utc": now_utc(),
        "target": TARGET,
    }
    begin(
        out,
        BASE,
        cfg,
        "Quarter turn one-step repairs",
        "New signed phases change local feasibility",
        files,
    )
    start, cpu = time.monotonic(), time.process_time()
    best = BEST
    pairs = make_model().pairs
    results = []
    counts = Counter()
    with (out / "grid.jsonl").open("w") as log:
        for path in paths:
            for quarter in range(4):
                if time.process_time() - cpu > 112:
                    break
                base = centered(path, quarter)
                points = (base[:, None, :] + np.array(DELTAS)).tolist()
                normals, lower = projections(points)
                tables = masks(base / 1e6, pairs)
                if path == BASE and quarter == 0:
                    control = solve(tables, normals, lower, Fraction("2.948526931600"))
                    assert control["witness"] is not None
                row = solve(tables, normals, lower, Fraction(str(TARGET)))
                row.update(path=str(path), quarter=quarter)
                counts.update(row["counts"])
                if row["witness"] is not None:
                    trial = (
                        np.array([p[k] for p, k in zip(points, row["witness"], strict=True)]) / 1e6
                    )
                    best = checkpoint(out, trial, best, counts, log, row)
                results.append(row)
                write_report(out / "progress.json", {"tests": len(results), "counts": counts})
    report = {
        "results": results,
        "counts": counts,
        "control": control,
        "source_official_radius": BEST,
        "best_official_radius": best,
        "search_cpu_s": time.process_time() - cpu,
        "search_wall_s": time.monotonic() - start,
    }
    write_report(out / "search.json", report)
    write_report(out / "result.json", verify(out, report))
    print(len(results), counts, best)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    main(parser.parse_args().out)
