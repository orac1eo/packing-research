"""Resolve thin wedge boundaries using the complete 4096-vertex polygons."""

import argparse
import time
from pathlib import Path

import numpy as np
from angle47 import HERE, MICRO, PROJECTED, begin, finish, true_areas
from paired import RUNS, sha256_file
from pilot41 import Shell, input_bank
from sweep47 import CPP, DEST, model, native, physical

OUT = RUNS / "r47b_check"


def cuts(g, bank):
    idx = np.flatnonzero(abs(bank[:, 9]) < 540)
    if not len(idx):
        return []
    x = model(g, bank[idx])
    sign = np.sign(x[:, 6])
    turn = round(2 * np.pi * MICRO)
    x[:, 1] -= sign * turn / MICRO
    x[:, 5] += sign * (2 * np.pi * MICRO - turn)
    x[:, 6] -= sign * turn
    out = np.zeros((len(idx), 10))
    native()(len(x), np.ascontiguousarray(x), out)
    return [len(idx), int((out[:, 5] != 999).sum())]


def offsets(x):
    h, a, d = x[3:6]
    choices = np.arange(-540, 541)
    b = np.tan((choices + d) / MICRO) * MICRO
    y1 = h + (a - 3e-7) * b
    y2 = h - (1 - 3e-7) * b
    area = (np.maximum(0, y1) ** 2 - np.maximum(0, y2) ** 2) / (2 * b)
    return choices[
        (area <= 1 + 1e-11) & (abs(choices + d) <= 512) & (abs(x[6] + choices) < np.pi * MICRO)
    ]


def run(out):
    samples = sorted(DEST.glob("*.npy"))
    start = begin(
        out,
        "Full polygon intersections confirm the long shifts and resolve every ambiguity.",
        120,
        [
            HERE / "check47.py",
            HERE / "sweep47.py",
            CPP,
            DEST / "result.json",
            *samples,
            *PROJECTED,
            input_bank(0),
            input_bank(1),
        ],
        wrap_threshold=540,
    )
    models = [Shell(k) for k in range(2)]
    records = []
    cache = {}
    rescued = {}
    for path in samples:
        k = int(path.stem[-1])
        g = models[k]
        branch = PROJECTED[k] if path.stem.startswith("projected") else input_bank(k)
        wrap = cuts(g, np.load(branch))
        cases = []
        for row in np.load(path):
            index = int(row[0])
            key = row[1:11].astype(int)
            x, z = row[11:18], row[18:28]
            if not (z[6] == 999 and z[5] != 999):
                continue
            allowed = offsets(x)
            test = np.unique(np.r_[allowed, np.arange(-3, 4)]) if z[7] != 999 else allowed
            marker = tuple(key)
            if marker not in cache:
                cache[marker] = true_areas(physical(g, key), test)
            areas = cache[marker]
            good = test[(areas <= 1).all(axis=1)]
            found = bool(len(good) and np.min(abs(good)) > 3)
            if found:
                rescued[marker] = int(
                    good[np.argmax((1 - areas[(areas <= 1).all(axis=1)]).min(axis=1))]
                )
            cases.append(
                {
                    "source_index": index,
                    "key": key.tolist(),
                    "offsets": test.tolist(),
                    "areas": areas.tolist(),
                    "passes": good.tolist(),
                    "new": found,
                }
            )
            assert time.process_time() - start[1] < 115
        record = {
            "source": path.name,
            "cut": wrap,
            "cases": cases,
            "beyond": sum(r["new"] for r in cases),
            "near": sum(bool(r["passes"]) and not r["new"] for r in cases),
        }
        print(path, wrap, len(cases), record["beyond"], record["near"], flush=True)
        records.append(record)
        finish(out, start, records=records)
    bank = np.array([[*key, j] for key, j in rescued.items()], dtype=np.int32)
    path = out / "rescued.npy"
    np.save(path, bank)
    print(bank)
    finish(out, start, records=records, sha256=sha256_file(path))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=OUT)
    run(parser.parse_args().out)
