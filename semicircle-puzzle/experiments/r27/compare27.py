"""Benchmark identical sphere searches and require identical final grid multisets."""

import argparse
import time
from collections import Counter
from hashlib import sha256
from pathlib import Path

import numpy as np
from _ledger import now_utc
from angles import CPP, PACKED, Window
from conflicts import BASE, BEST, FRAMES, TARGET, read, source, write_report
from free26 import Released

from semipack.io import sha256_file


def schedule(frame):
    if not frame:
        yield 0, 0, BEST + 1e-10, 0.092
    for i in range(1800, 2400):
        step = (i + 1) // 2 * (-1 if i % 2 else 1)
        yield step // 3, (0, -1, 1)[step % 3], TARGET, (0.082, 0.100, 0.116)[(i // 6) % 3]


def run(model, frame):
    counts = Counter()
    results = []
    start, cpu = time.perf_counter(), time.process_time()
    for index, args in enumerate(schedule(frame)):
        q, n, h = model.search(*args, 180000, 0.010)
        assert q is not None
        counts.update(
            visits=1, nodes=n, leaves=h, passed=len(q), limit=int(n >= 180000 or h >= 512)
        )
        if not index and not frame:
            assert any(np.array_equal(p, model.g.p) for p in q)
        results.extend((index, np.rint(p * 1e6).astype("<i8").tobytes()) for p in q)
    return {
        "counts": counts,
        "sha256": sha256(repr(sorted(results)).encode()).hexdigest(),
        "reductions": getattr(model, "reductions", counts["visits"]),
        "wall_s": time.perf_counter() - start,
        "cpu_s": time.process_time() - cpu,
    }


def main(out: Path):
    out.mkdir()
    files = [
        BASE,
        *map(source, FRAMES),
        CPP,
        PACKED,
        Path("experiments/r27/angles.py"),
        Path("experiments/r27/compare27.py"),
        Path("experiments/r26/free26.py"),
    ]
    write_report(
        out / "manifest.json",
        {
            "created_utc": now_utc(),
            "seed": "deterministic",
            "hypothesis": "Window reuse permits ten times as many complete searches per second",
            "budget_cpu_s": 180,
            "interval": [1800, 2400],
            "frames": [0, *FRAMES],
            "sources": {str(f): sha256_file(f) for f in files},
        },
    )
    from project import library

    library(PACKED)
    start, cpu = time.perf_counter(), time.process_time()
    rows = []
    for frame in (0, *FRAMES):
        p = read(source(frame) if frame else BASE)
        for label, model in (
            ("original", Released(p, 0.00014)),
            ("window", Window(p, 0.00014)),
            ("separated", Window(p, 0.00014, True)),
            ("packed", Window(p, 0.00014, "packed")),
        ):
            record = run(model, frame)
            rows.append({"frame": frame, "method": label, **record})
            write_report(
                out / "result.json",
                {
                    "cases": rows,
                    "cpu_s": time.process_time() - cpu,
                    "wall_s": time.perf_counter() - start,
                },
            )
            print(frame, label, record["counts"], round(record["wall_s"], 4), flush=True)
        assert len({r["sha256"] for r in rows[-4:]}) == 1
        assert all(r["counts"]["limit"] == 0 for r in rows[-4:])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    main(parser.parse_args().out)
