"""Compare conditional rankings prospectively within each archived score band."""

import argparse
import json
import time
from pathlib import Path

import numpy as np
from arc46 import CPP
from paired import RUNS, write_report
from partition46 import Triangles
from pilot41 import Shell, input_bank
from rank46 import NARROW, WIDE, trials
from support46 import CONTROL, HERE, declare

SIZE = 8192


def sample(bank, key, tilt):
    """Uniformly spaced bank rows plus the control, with the supplied relative tilt."""
    ids = np.arange(SIZE) * len(bank) // SIZE
    selected = bank[ids].copy()
    if not np.any((selected[:, :10] == key).all(axis=1)):
        selected[-1, :10] = key
    idx = int(np.flatnonzero((selected[:, :10] == key).all(axis=1))[0])
    selected[:, 10] = tilt
    return selected, idx


def run(out: Path):
    declare(
        out,
        "Matched support ranking on uniformly spaced archived bank rows",
        "At their own target, the narrow correction improves the median two-fixed control rank.",
        [
            HERE / "ablate46.py",
            HERE / "rank46.py",
            HERE / "arc46.py",
            CPP,
            HERE / "partition46.py",
            CONTROL / "result.json",
            input_bank(0),
            input_bank(1),
        ],
        104,
        rows=SIZE,
        score_pad=2e-12,
        widths=[WIDE, NARROW],
        tilt="known",
    )
    wall, cpu = time.monotonic(), time.process_time()
    records = []
    for k in (0, 1):
        m = Triangles(Shell(k), k)
        bank = np.load(input_bank(k))
        for r in json.loads((CONTROL / "result.json").read_bytes())["cases"]:
            if r["branch"] != k or time.process_time() - cpu > 91:
                continue
            rows, j = sample(bank, np.array(r["key"]), r["tilt"])
            data = np.vstack(
                [trials(m, a, r["score"] + 2e-12, WIDE, NARROW)[0] for a in np.array_split(rows, 8)]
            )
            total, fixed, wide, thin, nw, nt, _ = data.T
            rank = [
                int((z > z[j]).sum()) + 1
                for z in (total, total - fixed + wide, total - fixed + thin)
            ]
            records.append(
                {
                    "path": r["path"],
                    "branch": k,
                    "fixed": r["fixed_count"],
                    "ranks": rank,
                    "hits": [int(nw[j]), int(nt[j])],
                }
            )
            print(records[-1], flush=True)
    write_report(
        out / "result.json",
        {"records": records, "cpu_s": time.process_time() - cpu, "wall_s": time.monotonic() - wall},
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=RUNS / "r46b_ablate")
    run(parser.parse_args().out)
