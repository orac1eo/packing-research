"""Compare 31- and 27-variable searches at the measured support of seven grids."""

import argparse
import json
from pathlib import Path

import numpy as np
from audit45 import encode, pose
from batch41 import prepare as old_prepare
from batch41 import solve as old_solve
from control import rel
from paired import RUNS
from pilot41 import Shell
from section49 import decode, prepare, solve
from support49 import HERE, OUT, begin, finish

OUTPUT = RUNS / "r49c_control"
SOURCE = OUT / "controls.json"
SPREAD = 400
TRUST = 1450


def model(branch):
    g = Shell(branch, SPREAD, TRUST)
    g.pad[:] = 0.005
    g.pad[g.fixed_pairs] = 0.00035
    return g


def fixture(item):
    row = item["row"]
    ref = item["reference"]
    grid = pose(Path(ref["path"]))
    task = np.array([ref["key"] + [ref["tilt"], 0]], np.int32)
    return np.array([row]), grid, task


def trial(g, item, window):
    row, grid, task = fixture(item)
    args, meta = prepare(g, task, row)
    x = rel(grid) - rel(meta[0][0] * 1e-6)
    x[8, 2] = 0
    u = meta[1][0]
    y = np.rint(np.linalg.lstsq(u, x.ravel(), rcond=None)[0])
    np.testing.assert_array_equal(u @ y, x.ravel())
    new_norm = float(np.linalg.norm(args[0][0] @ y - args[1][0]))
    stats, hits = solve(args, window, TRUST, 500000)
    residual = args[0][0] @ y - args[1][0]
    prefix_norm = float(
        np.sqrt(
            np.max(np.cumsum(residual[::-1] ** 2) / np.minimum(1, (np.arange(1, 28) + 15) / 27))
        )
    )
    recovered = bool(np.any((hits == y).all(axis=1)))
    exact = False
    for _, candidate in decode(meta, stats, hits):
        delta = rel(candidate) - rel(grid)
        delta[8, 2] = 0
        exact |= not delta.any()
    assert exact == recovered
    old, control = old_prepare(g, task, row[0, 9] * 1e-6 + 1e-9, 0)
    z, _ = encode(control, grid)
    old_norm = float(np.linalg.norm(old[0][0] @ z - old[1][0]))
    prior, h = old_solve(old, 500000, window, TRUST)
    return {
        "path": item["reference"]["path"],
        "window": window,
        "new_norm": new_norm,
        "old_norm": old_norm,
        "required_at_offset15": prefix_norm,
        "new_recovery": recovered,
        "old_recovery": bool(np.any((h == z).all(axis=1))),
        "new_counts": stats[0].tolist(),
        "old_counts": prior[0].tolist(),
    }


def run(out):
    refs = json.loads(SOURCE.read_bytes())
    method = "Compare the original shell and the 27-variable support slice"
    hypothesis = "The slice recovers all seven support grids and contracts the search tree."
    windows = (0.071, 0.085)
    mark = begin(
        out,
        method,
        hypothesis,
        55,
        120,
        [
            HERE / "control49.py",
            HERE / "section49.py",
            SOURCE,
            *[Path(r["reference"]["path"]) for r in refs],
        ],
        windows=windows,
        trust=TRUST,
        spread=SPREAD,
    )
    models = [model(k) for k in range(2)]
    records = []
    for w in windows:
        for item in refs:
            q = trial(models[item["reference"]["branch"]], item, w)
            records.append(q)
            print(q["window"], q["new_recovery"], q["new_counts"], flush=True)
            finish(out, mark, records=records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=OUTPUT)
    run(parser.parse_args().out)
