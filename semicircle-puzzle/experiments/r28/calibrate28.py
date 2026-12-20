"""Recover the accepted placement from an anchor without using its free coordinates."""

import argparse
import time
from collections import Counter
from pathlib import Path

import numpy as np
from _ledger import now_utc
from conflicts import BASE, BEST, TARGET, read, write_report
from extend import BANK, CONTROL, Extension
from geometric import check_angles
from search import INITIAL

from semipack.geometry import min_enclosing_circle
from semipack.io import sha256_file

SETTINGS = (((0, 0), 325, 0.0075, 700), ((450, 110), 500, 0.0077, 900))


def evaluate(model, pool, indices, radius, control=False):
    start, cpu = time.monotonic(), time.process_time()
    counts = Counter()
    expected = read(BASE)
    rows = []
    model.last = None
    for idx in indices:
        target = BEST + 1e-9 if control else TARGET
        for branch, n, h, trials in model.candidates(pool[idx], target, radius, 160000, 3, 750):
            counts.update(visits=1, nodes=n, leaves=h, limited=int(n >= 160000 or h >= 512))
            for p in trials:
                matches = np.array_equal(p, expected)
                q, areas, change = check_angles(p, model.model.pairs)
                r = min_enclosing_circle(p[:, :2], p[:, 2])[2]
                counts.update(
                    recovered=int(matches), area_pass=int(q is not None), smaller=int(r < BEST)
                )
                rows.append(
                    {
                        "index": int(idx),
                        "branch": branch,
                        "mec": r,
                        "max_area": float(areas.max()),
                        "angle8": change,
                        "control": matches,
                    }
                )
    return {
        "counts": counts,
        "rows": rows,
        "cpu_s": time.process_time() - cpu,
        "wall_s": time.monotonic() - start,
    }


def main(out):
    out.mkdir()
    files = [
        INITIAL,
        BASE,
        BANK,
        Path("experiments/r28/extend.py"),
        Path("experiments/r28/calibrate28.py"),
        Path("experiments/r27/packed.cpp"),
    ]
    write_report(
        out / "manifest.json",
        {
            "created_utc": now_utc(),
            "seed": "deterministic",
            "budget_cpu_s": 150,
            "hypothesis": "Exact reconstruction of all rows preserves control",
            "settings": SETTINGS,
            "sources": {str(f): sha256_file(f) for f in files},
        },
    )
    start, cpu = time.monotonic(), time.process_time()
    pool = np.load(BANK)
    cases = []
    for settings in SETTINGS:
        model = Extension(*settings)
        for control in (True, False):
            indices = [CONTROL] if control else np.argsort(pool[:384, 0])
            for radius in (0.064, 0.077, 0.090):
                if time.process_time() - cpu > 116:
                    break
                r = evaluate(model, pool, indices, radius, control)
                print(settings[0], control, radius, r["counts"], r["cpu_s"], flush=True)
                cases.append(r | {"settings": settings, "control": control, "radius": radius})
                write_report(
                    out / "result.json",
                    {
                        "cases": cases,
                        "wall_s": time.monotonic() - start,
                        "cpu_s": time.process_time() - cpu,
                    },
                )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    main(parser.parse_args().out)
