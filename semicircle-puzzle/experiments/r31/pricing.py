"""Price the change from the solver's safety margin to the polygon area rule."""

import argparse
import json
import time
from pathlib import Path

import numpy as np
from _ledger import now_utc
from conflicts import BASE, BEST, ROOT, read, write_report
from corner import ACTIVE
from extend import BANK, CONTROL, Extension
from pilot30 import cases
from project import PAIRS
from r12_search import CAP
from r13c_stress import constraints
from semicircle_packing.config import OVERLAP_TOL

from semipack.io import sha256_file

SLACK = ROOT / "r31a_slack/result.json"
SOURCE = Path("experiments/r31/pricing.py")
CONFIG = {
    3101: ((450, 110), False, False, 0.078),
    3102: ((450, 110), True, False, 0.078),
    3103: ((450, 110), True, True, 0.082),
    3104: ((0, 0), True, True, 0.082),
}


def factors(slacks: np.ndarray) -> np.ndarray:
    """Relative row weights with geometric mean one over variable rows."""
    active = slacks[PAIRS]
    scale = np.clip(active / np.median(active), 0.5, 2.0) ** -0.5
    return scale / np.exp(np.log(scale).mean())


def price(seed: int):
    shift, full, template, _ = CONFIG[seed]
    g = Extension(shift, 470, 0.0075, 890)
    _, scale = constraints(g.model, np.zeros(45))
    gain = (OVERLAP_TOL - CAP) * 1e6 / scale
    estimate = float(g.w[:30] @ gain * 1e-6)
    if full:
        g.b[:30] += gain
    if template:
        reference = json.loads(SLACK.read_text())["cases"][0]
        assert np.array_equal(reference["active"], g.model.edges)
        g.w[PAIRS] *= factors(OVERLAP_TOL - np.array(reference["areas"]))
        g.fit[ACTIVE] = g.w[ACTIVE, None] * g.a[ACTIVE, :45]
    return g, estimate


def control(out: Path):
    out.mkdir()
    write_report(
        out / "manifest.json",
        {
            "created_utc": now_utc(),
            "seed": "deterministic",
            "budget_cpu_s": 120,
            "settings": CONFIG,
            "hypothesis": "Recover the incumbent with repriced rows",
            "inputs": {str(f): sha256_file(f) for f in [BASE, SOURCE, SLACK, BANK]},
        },
    )
    t, cpu = time.perf_counter(), time.process_time()
    rows = []
    for seed, (_, _, _, radius) in CONFIG.items():
        g, estimate = price(seed)
        anchor = np.load(BANK, mmap_mode="r")[CONTROL]
        found = list(cases(g, anchor, BEST + 1e-9, radius, [0, 1]))
        rows.append(
            {
                "seed": seed,
                "estimated_gain": estimate,
                "nodes": sum(n for _, n, _ in found),
                "recovered": any(
                    np.array_equal(read(BASE), p) for _, _, trials in found for p in trials
                ),
            }
        )
    write_report(
        out / "result.json",
        {"cases": rows, "cpu_s": time.process_time() - cpu, "wall_s": time.perf_counter() - t},
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    control(parser.parse_args().out)
