"""Matched control and common-list comparison for curvature screening."""

import argparse
import time
from pathlib import Path

import numpy as np
from _ledger import now_utc
from calibrate28 import SETTINGS, evaluate
from conflicts import BASE, write_report
from coupled import CPP, Coupled, library
from extend import BANK, CONTROL, Extension

from semipack.io import sha256_file


def main(out):
    out.mkdir()
    indices = np.unique(
        np.r_[np.arange(192), 196, 20462, 18867, 24766, 943, 269, 243, 250, 327, 362]
    )
    inputs = [
        BASE,
        BANK,
        CPP,
        *[Path("experiments/r29") / n for n in ("coupled.py", "stress29.py", "check29.py")],
    ]
    write_report(
        out / "manifest.json",
        {
            "created_utc": now_utc(),
            "seed": "deterministic",
            "budget_cpu_s": 150,
            "shared": "A",
            "target": "leader",
            "controls": [CONTROL],
            "indices": indices.tolist(),
            "sources": {str(p): sha256_file(p) for p in inputs},
        },
    )
    library(CPP)
    start, cpu = time.monotonic(), time.process_time()
    pool = np.load(BANK)
    cases = []
    for settings in SETTINGS:
        for name, model in (
            ("independent", Extension(*settings)),
            ("curved", Coupled(*settings, aggregate=False)),
            ("joint", Coupled(*settings)),
        ):
            for positive in (True, False):
                if time.process_time() - cpu > 127:
                    break
                r = evaluate(model, pool, [CONTROL] if positive else indices, 0.081, positive)
                print(settings[0], name, positive, r["counts"], r["cpu_s"], flush=True)
                record = {"method": name, "settings": settings, "positive": positive, **r}
                if hasattr(model, "quad"):
                    record.update(weights=model.combinations.tolist(), bounds=model.quad.tolist())
                cases.append(record)
                write_report(
                    out / "result.json",
                    {
                        "cases": cases,
                        "wall_s": time.monotonic() - start,
                        "cpu_s": time.process_time() - cpu,
                    },
                )
                if positive:
                    assert r["counts"]["recovered"] > 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    main(parser.parse_args().out)
