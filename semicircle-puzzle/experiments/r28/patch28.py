"""Test one-step compatibility of calibration failures on actual polygon patches."""

import argparse
import json
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
from conflicts import BASE, BEST, ROOT, TARGET, read, write_report
from extend import BANK, Extension
from pilot import THREAD_ENV, begin, checkpoint, verify
from repair import DELTAS, masks, projections, solve

from semipack.io import sha256_file


def check(p, pairs, target):
    points = np.rint(p * 1e6).astype(int)[:, None, :] + np.array(DELTAS)
    normals, lower = projections(points.tolist())
    result = solve(masks(p, pairs), normals, lower, Fraction(str(target)))
    if result["witness"] is None:
        return result, None
    return result, points[np.arange(15), result["witness"]] / 1e6


def main(out):
    path = ROOT / "r28a_calibrate/result.json"
    cases = json.loads(path.read_bytes())["cases"]
    take = {}
    for case in cases:
        if case["control"] or case["radius"] != 0.09:
            continue
        for row in case["rows"]:
            if row["mec"] >= TARGET:
                continue
            key = (tuple(case["settings"][0]), row["index"], row["branch"])
            if key not in take or take[key][0] > row["max_area"]:
                take[key] = (row["max_area"], case["settings"])
    cfg = {
        "seed": "deterministic",
        "threads": THREAD_ENV,
        "budget_s": 60,
        "shared": "B/C calibration",
        "input": sha256_file(path),
        "pool": sha256_file(BANK),
        "selection": "Least maximum patch area per reference, frame and tilt in the 0.09 calibration, below target",
    }
    begin(
        out,
        BASE,
        cfg,
        "One-step patch compatibility",
        "A small local move repairs a profiled near miss",
        [
            Path("experiments/r28/patch28.py"),
            Path("experiments/r28/extend.py"),
            Path("experiments/r24/repair.py"),
            Path("experiments/r16_box.py"),
        ],
    )
    start, cpu = time.monotonic(), time.process_time()
    pool = np.load(BANK)
    models = {}
    best = BEST
    rows = []
    from collections import Counter

    counts = Counter()
    with (out / "grid.jsonl").open("w") as log:
        for (shift, idx, branch), (area, settings) in sorted(
            take.items(), key=lambda item: item[1][0]
        ):
            if time.process_time() - cpu > 55:
                break
            if shift not in models:
                models[shift] = Extension(*settings)
            model = models[shift]
            model.last = None
            trials = list(model.candidates(pool[idx], TARGET, 0.09, 160000, 3, 750))[branch][-1]
            from geometric import check_angles

            diffs = [abs(max(check_angles(p, model.model.pairs)[1]) - area) for p in trials]
            record = {"shift": shift, "index": idx, "tilt": branch, "area": area}
            if not diffs or min(diffs) > 1e-13:
                rows.append(record | {"status": "unmatched"})
                continue
            p = trials[np.argmin(diffs)]
            result, q = check(p, model.model.pairs, TARGET)
            rows.append(record | result)
            if q is not None:
                best = checkpoint(out, q, best, counts, log, record)
        control, _ = check(read(BASE), next(iter(models.values())).model.pairs, BEST + 1e-10)
        assert control["witness"] is not None
    search = {
        "planned": len(take),
        "cases": rows,
        "control": control,
        "counts": counts,
        "source_official_radius": BEST,
        "best_official_radius": best,
        "search_cpu_s": time.process_time() - cpu,
        "search_wall_s": time.monotonic() - start,
    }
    write_report(out / "search.json", search)
    write_report(out / "result.json", verify(out, search))
    print(len(rows), len(take), counts, best, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    main(parser.parse_args().out)
