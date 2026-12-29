"""Test every permitted signed angle of body 8 by two independent contact bounds."""

import argparse
import ctypes
import json
import subprocess
import tempfile
import time
from functools import lru_cache
from pathlib import Path

import numpy as np
from angle47 import HERE, MICRO, OUTPUT, PROJECTED, SOURCE, begin, finish, wrap
from paired import CORE, RUNS, rotations, sha256_file
from pilot41 import Shell, input_bank

CPP = HERE / "arcs.cpp"
DEST = RUNS / "r47b_sweep"


@lru_cache
def native():
    with tempfile.TemporaryDirectory() as tmp:
        lib = Path(tmp) / "arcs.so"
        subprocess.run(
            ["c++", "-std=c++17", "-O3", "-march=native", "-shared", "-fPIC", CPP, "-o", lib],
            check=True,
        )
        f = ctypes.CDLL(str(lib)).sweep
    x = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    f.argtypes = [ctypes.c_int, x, x]
    f.restype = None
    return f


def model(g, rows):
    theta = rows[:, 0] / MICRO
    beta = rows[:, 9] / MICRO
    gamma = wrap(theta + g.original[8, 2]) * MICRO
    eight = np.rint(gamma)
    z = rows[:, 3:5]
    v = z - rows[:, 7:9]
    normal = np.column_stack((np.cos(beta), np.sin(beta)))
    h = (v * normal).sum(axis=1)
    a = 1 + (v * normal[:, ::-1] * [-1, 1]).sum(axis=1) / MICRO
    d = wrap(eight / MICRO - beta - np.pi) * MICRO
    phi = np.arctan2(z[:, 1], z[:, 0])
    return np.column_stack(
        [theta - phi, eight / MICRO - phi, np.linalg.norm(z, axis=1) / MICRO, h, a, d, eight]
    )


def scan(x):
    assert x.shape[1] == 7 and np.isfinite(x).all()
    low = x.min(axis=0)
    high = x.max(axis=0)
    assert np.all(low[2:] > [1.99985, -20, 0.146, 18, -np.pi * MICRO]), low
    assert np.all(high[2:] < [2, 20, 0.148, 28, np.pi * MICRO]), high
    assert np.min(np.cos(x[:, 0])) > 0.1 and np.max(np.cos(x[:, 1])) < -0.1
    result = np.zeros((len(x), 10))
    native()(len(x), np.ascontiguousarray(x, dtype=float), result)
    return result


def fixed(g, keys):
    turn = rotations(keys[:, 0].astype(float))
    p = g.original
    x = np.zeros((len(keys), 15, 3))
    x[:, CORE, :2] = (
        keys[:, 1:9].reshape(-1, 4, 2) @ turn.transpose(0, 2, 1) - (p[CORE, :2] - p[1, :2]) * MICRO
    )
    for i in (8, 9):
        t = wrap(p[i, 2] + keys[:, 0] / MICRO) * MICRO
        x[:, i, 2] = (keys[:, 9] if i == 9 else np.rint(t)) - t
    rows = g.fixed_pairs
    return g.b[rows] - x.reshape(-1, 45) @ g.a[rows, :45].T


def physical(g, key):
    x = model(g, key[None])[0]
    p = np.zeros((15, 3))
    p[CORE, :2] = key[1:9].reshape(4, 2) / MICRO
    p[[1, 8, 9], 2] = np.array([key[0], x[6], key[9]]) / MICRO
    return p


def check(g, k, refs, diag):
    lookup = {r["path"]: r for r in diag["records"][k]["cases"]}
    records = []
    for q in refs:
        if q["branch"] != k:
            continue
        key = np.array(q["key"])
        x = model(g, key[None])
        z = scan(x)[0]
        actual = np.array(lookup[q["path"]]["areas"])[12]
        assert z[6] != 999
        records.append({"path": q["path"], "errors": (z[:2] - actual).tolist(), "found": int(z[6])})
    return records


def run(out):
    start = begin(
        out,
        "A key in either R40 schedule or R43 projected bank needs more than three steps of angle repair.",
        145,
        [
            SOURCE,
            OUTPUT / "result.json",
            CPP,
            HERE / "sweep47.py",
            *PROJECTED,
            input_bank(0),
            input_bank(1),
        ],
        signed_difference=[-512, 512],
        rectangle_inset=3e-7,
        pad=[0.00035, 0.0015],
        batch=12000,
    )
    refs = json.loads(SOURCE.read_bytes())["cases"]
    diag = json.loads((OUTPUT / "result.json").read_bytes())
    records = []
    for k in (0, 1):
        g = Shell(k)
        controls = check(g, k, refs, diag)
        print("controls", k, np.max(np.abs([q["errors"] for q in controls]), axis=0), flush=True)
        for label, path in [("volume", input_bank(k)), ("projected", PROJECTED[k])]:
            rows = np.load(path)[:, :10]
            outputs = []
            for i in range(0, len(rows), 12000):
                if time.process_time() - start[1] > 137:
                    break
                keys = rows[i : i + 12000]
                x = model(g, keys)
                outputs.append(np.column_stack((x, scan(x), fixed(g, keys))))
            data = np.vstack(outputs)
            x, z, s = data[:, :7], data[:, 7:17], data[:, 17:]
            can = z[:, 7] != 999
            maybe = z[:, 5] != 999
            rescue = (z[:, 6] == 999) & maybe
            ambiguous = maybe & ~can
            price = s[:, [0, 3]].min(axis=1)
            other = s[:, [1, 2, 4, 5]].min(axis=1)
            facts = {
                "branch": k,
                "name": label,
                "checked": len(z),
                "source_rows": len(rows),
                "bounds": [x.min(axis=0).tolist(), x.max(axis=0).tolist()],
                "old_shift": int(sum(z[:, 6] != 999)),
                "possible": int(maybe.sum()),
                "confirmed": int(can.sum()),
                "ambiguous": int(ambiguous.sum()),
                "beyond": int(sum(rescue)),
                "angle_tests": int(z[:, 9].sum()),
                "needs_change": int(sum(can & ((z[:, 0] > 1) | (z[:, 1] > 1)))),
                "rejected": int(sum(~maybe)),
                "radial_failure": int(sum(z[:, 0] > 1)),
                "controls": controls,
                "preselection": [],
            }
            for pad in (0, 0.00035, 0.0015):
                allowed = other >= -pad
                selected = allowed & (price >= -pad)
                facts["preselection"].append(
                    {
                        "pad": pad,
                        "selected": int(sum(selected)),
                        "false_positive": int(sum(selected & ~maybe)),
                        "false_negative": int(sum(allowed & (price < -pad) & can)),
                        "unresolved": int(sum(allowed & ambiguous)),
                        "new_shift": int(sum(allowed & rescue)),
                    }
                )
            ids = np.unique(
                np.r_[
                    np.flatnonzero(rescue),
                    np.flatnonzero((price < -0.00035) & can),
                    np.argsort(abs(z[:, 0] - 1))[:30],
                    np.argsort(abs(z[:, 2] - 1))[:30],
                ]
            )
            target = out / f"{label}{k}.npy"
            np.save(target, np.column_stack((ids, rows[ids], data[ids])))
            facts.update(sample_sha256=sha256_file(target), sample_size=len(ids))
            records.append(facts)
            print({a: b for a, b in facts.items() if a not in ["bounds", "controls"]}, flush=True)
            finish(out, start, records=records)
            if len(z) < len(rows):
                return


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=DEST)
    run(ap.parse_args().out)
