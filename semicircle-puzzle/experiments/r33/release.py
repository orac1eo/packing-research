"""Minimize the number of exterior poses allowed to move in a contact model."""

import argparse
import time
import warnings
from collections import Counter
from pathlib import Path

import numpy as np
from conflicts import BASE, BEST, TARGET, contact_system, read, write_report
from pilot import THREAD_ENV, begin, checkpoint, verify
from scipy.optimize import OptimizeWarning, linprog
from slack import FILES
from tilts import constraints

from semipack.caps import ContactPatches
from semipack.geometry import min_enclosing_circle

PATCH = (0, 3, 7, 13, 14)
OUTSIDE = [j for j in range(15) if j not in PATCH]
WIDTHS = (32, 512)
MODES = ("real", "patch", "all")


def system(g, width, target):
    """Gate all three pose components with one binary variable per body."""
    A, b = constraints(g, target)
    gate = np.eye(45)[[3 * j + k for j in OUTSIDE for k in range(3)]]
    selectors = np.repeat(-width * np.eye(len(OUTSIDE)), 3, axis=0)
    return np.block(
        [[A[:, :45], np.zeros((len(b), len(OUTSIDE)))], [gate, selectors], [-gate, selectors]]
    ), np.r_[b, np.zeros(2 * len(gate))]


def optimum(g, width, target, mode, limit):
    matrix, rhs = system(g, width, target)
    integral = [int(mode == "all" or (mode == "patch" and j // 3 in PATCH)) for j in range(45)]
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore", message="Unrecognized options detected.*", category=OptimizeWarning
        )
        fit = linprog(
            np.r_[np.zeros(45), np.ones(len(OUTSIDE))],
            matrix,
            rhs,
            bounds=[(-width, width)] * 45 + [(0, 1)] * len(OUTSIDE),
            integrality=integral + [1] * len(OUTSIDE),
            options={"threads": 1, "time_limit": limit, "mip_rel_gap": 0.0},
        )
    row = {
        "mode": mode,
        "width": width,
        "status": int(fit.status),
        "extra": fit.fun,
        "lower": fit.get("mip_dual_bound"),
        "message": fit.message,
    }
    if fit.x is not None:
        row["released"] = [i for i, x in zip(OUTSIDE, fit.x[45:], strict=True) if x > 0.5]
        row["delta"] = fit.x[:45].reshape(-1, 3).tolist()
    return row


def main(out):
    cfg = {
        "seed": 3300,
        "budget_s": 150,
        "widths": WIDTHS,
        "modes": MODES,
        "target": TARGET,
        "patch": PATCH,
        "threads": THREAD_ENV,
        "limits": [2, 4, 8],
    }
    begin(
        out,
        BASE,
        cfg,
        "Minimum exterior changes",
        "The diameter pair needs additional neighbors",
        [
            *FILES,
            Path("experiments/r33/release.py"),
            Path("experiments/r25/tilts.py"),
            Path("experiments/r25/conflicts.py"),
        ],
    )
    t, cpu = time.monotonic(), time.process_time()
    counts = Counter()
    best = BEST
    rows = []
    with (out / "grid.jsonl").open("w") as log:
        for path in FILES:
            g = contact_system(read(path))
            target = BEST + 1e-9 if path == BASE else TARGET
            for width in WIDTHS[:1] if path == BASE else WIDTHS:
                for mode, limit in zip(MODES, cfg["limits"], strict=True):
                    if time.process_time() - cpu > 135:
                        break
                    row = optimum(g, width, target, mode, limit)
                    row.update(source=str(path), target=target)
                    if "delta" in row:
                        p = np.rint(g.p * 1e6 + np.array(row["delta"])) / 1e6
                        area = ContactPatches(p, g.pairs, 1e-7).areas(p)
                        row["rounded_peak_area"] = float(area.max())
                        row["rounded_radius"] = min_enclosing_circle(p[:, :2], p[:, 2])[2]
                        best = checkpoint(out, p, best, counts, log, row)
                    rows.append(row)
                    print(
                        path.parent.name,
                        width,
                        mode,
                        row["status"],
                        row["extra"],
                        row.get("released"),
                        flush=True,
                    )
                    write_report(out / "progress.json", {"rows": rows})
    r = {
        "rows": rows,
        "counts": counts,
        "best_official_radius": best,
        "source_official_radius": BEST,
        "search_wall_s": time.monotonic() - t,
        "search_cpu_s": time.process_time() - cpu,
    }
    write_report(out / "search.json", r)
    write_report(out / "result.json", verify(out, r))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    main(parser.parse_args().out)
