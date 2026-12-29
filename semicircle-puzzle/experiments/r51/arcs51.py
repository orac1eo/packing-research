"""Native one-fixed support joins and a matched nested-enumeration test."""

import argparse
import ctypes
import json
import subprocess
import tempfile
import time
from functools import lru_cache
from pathlib import Path

import numpy as np
from double46 import other
from paired import RUNS, write_report
from partition46 import Triangles
from pilot41 import SUPPORT, Shell, input_bank
from support46 import SCALE, declare, support_rows
from support48 import ARC, sweep
from support49 import FILES, capture

HERE = Path("experiments/r51")
CPP = HERE / "join51.cpp"
SOURCES = [HERE / "arcs51.py", CPP, ARC, *FILES, HERE.parent / "r46b/partition46.py"]
W = 2e-6
UP = 1.3e-12
H = SUPPORT + UP
ONE = RUNS / "r49c_supports/controls.json"
TWO = RUNS / "r48b_corrected/controls.json"


@lru_cache
def native():
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "join.so"
        subprocess.run(
            ["c++", "-std=c++17", "-march=native", "-O3", "-shared", "-fPIC", CPP, "-o", path],
            check=True,
        )
        f = ctypes.CDLL(str(path)).join_arcs
    a = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    b = np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS")
    f.argtypes = [a, a, b, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_int, a]
    f.restype = ctypes.c_int
    return f


def join(p, o, rows, high=H, width=W):
    if p.shape != (11, 2) or o.shape != (2,) or rows.shape != (35, 3):
        raise ValueError("Expected eleven supports and 35 one-fixed triples")
    if not 0 < width <= 0.0004:
        raise ValueError("Use a positive thin band in grid steps")
    dest = np.empty((64, 10))
    while True:
        n = native()(p, o, rows, len(rows), high * SCALE, width, len(dest), dest)
        if n <= len(dest):
            return dest[:n].copy()
        dest = np.empty((n, 10))


def sorted_rows(rows):
    return rows[np.lexsort(rows[:, 6::-1].T)]


def run(out):
    declare(
        out,
        "Join feasible intervals on each fixed support circle",
        "The interval join matches the nested sweep and recovers all prior one-fixed controls at lower cost.",
        [*SOURCES, ONE, TWO, input_bank(0), input_bank(1)],
        135,
        upper=UP,
        width=W,
    )
    start, cpu = time.monotonic(), time.process_time()
    models = [Triangles(Shell(k), k) for k in (0, 1)]
    comparisons = []
    controls = []
    native()
    for k, m in enumerate(models):
        rows = np.ascontiguousarray(other(m), np.int32)
        bank = np.load(input_bank(k))
        for case in json.loads(TWO.read_bytes()):
            ref = case["reference"]
            if ref["branch"] != k:
                continue
            key = np.array([ref["key"] + [ref["tilt"], 0]])
            _, tri, h, _, _ = sweep(m, key, ref["score"] + UP, 2.8e-6)
            found = (np.sort(tri, axis=1) == ref["rows"]).all(axis=1) & (
                h[:, :2] == case["row"][5:7]
            ).all(axis=1)
            controls.append({"class": 2, "path": ref["path"], "hits": int(found.sum())})
        for case in json.loads(ONE.read_bytes()):
            ref = case["reference"]
            if ref["branch"] != k:
                continue
            key = np.array([ref["key"] + [ref["tilt"], 0]])
            p, o = support_rows(m.g, key)
            hits = join(p[0], o[0], rows, ref["score"] + UP)
            controls.append(
                {
                    "class": 1,
                    "path": ref["path"],
                    "hits": int((hits[:, :7] == case["row"][2:9]).all(axis=1).sum()),
                }
            )
        for index in [0, 1, 2, 5, 44, 305, 1922, 5300, 18500, 54900, 127019, 179999]:
            p, o = support_rows(m.g, bank[[index]])
            for width in (W, 0.00035):
                t = time.process_time()
                fast = join(p[0], o[0], rows, H, width)
                tf = time.process_time() - t
                t = time.process_time()
                old = capture(m, bank[index], H, width)[2]
                ts = time.process_time() - t
                match = np.array_equal(sorted_rows(fast)[:, :7], sorted_rows(old)[:, :7])
                comparisons.append(
                    {
                        "branch": k,
                        "index": index,
                        "width": width,
                        "fast": len(fast),
                        "old": len(old),
                        "joined_cpu_s": tf,
                        "nested_cpu_s": ts,
                        "matched": match,
                    }
                )
    result = {
        "controls": controls,
        "comparisons": comparisons,
        "cpu_s": time.process_time() - cpu,
        "wall_s": time.monotonic() - start,
    }
    write_report(out / "result.json", result)
    print(
        "controls",
        sum(c["hits"] == 1 for c in controls),
        "comparisons",
        sum(c["matched"] for c in comparisons),
        len(comparisons),
    )
    print([c for c in comparisons if not c["matched"]][:4])


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=RUNS / "r51b_join")
    run(ap.parse_args().out)
