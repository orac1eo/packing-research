"""Recover supports without supplying any free integer center."""

import argparse
import ctypes
import json
import subprocess
import tempfile
import time
from functools import lru_cache
from pathlib import Path

import numpy as np
from arc46 import CPP, EXTENT, sweep
from audit45 import pose
from control import rel
from paired import RUNS, write_report
from partition46 import Triangles
from pilot41 import SUPPORT, Shell, input_bank
from rank46 import NARROW, WIDE, order
from support46 import CONTROL, FIX, FREE, HERE, SCALE, TEMPLATE, declare, support_rows

SOURCE = HERE / "two46.cpp"
BOUND = 0.75


@lru_cache
def native():
    with tempfile.TemporaryDirectory() as tmp:
        lib = Path(tmp) / "two.so"
        subprocess.run(
            ["c++", "-std=c++17", "-O3", "-march=native", "-fPIC", "-shared", SOURCE, "-o", lib],
            check=True,
        )
        f = ctypes.CDLL(str(lib)).two
    a = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    b = np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS")
    f.argtypes = [a, a, b, ctypes.c_int, *[ctypes.c_double] * 5, ctypes.c_void_p, a]
    f.restype = None
    return f


def scan(p, o, rows, high, width, thin, expected=None):
    p, o = np.ascontiguousarray(p, float), np.ascontiguousarray(o, float)
    rows = np.ascontiguousarray(rows, np.int32)
    assert p.shape == (11, 2) and o.shape == (2,) and rows.shape == (len(rows), 3)
    assert np.all(np.isin(rows[:, 0], FIX)) and np.all(np.isin(rows[:, 1:], FREE))
    ptr = None
    if expected is not None:
        e = np.ascontiguousarray(expected, float)
        assert e.shape == (11, 2)
        ptr = e.ctypes.data
    output = np.zeros((len(rows), 7))
    native()(p, o, rows, len(rows), high, width, thin, EXTENT, BOUND, ptr, output)
    return output


def other(m):
    pairs = []
    for r in m.rows:
        fixed = r[np.isin(r, FIX)]
        if len(fixed) == 1:
            pairs.append(np.r_[fixed, r[np.isin(r, FREE)]])
    return np.array(pairs)


def main(out: Path):
    cases = json.loads((CONTROL / "result.json").read_bytes())["cases"]
    files = [
        HERE / "double46.py",
        HERE / "arc46.py",
        HERE / "rank46.py",
        HERE / "partition46.py",
        SOURCE,
        CPP,
        CONTROL / "result.json",
        input_bank(0),
        input_bank(1),
        *[Path(r["path"]) for r in cases],
    ]
    declare(
        out,
        "Nested bounded sweep for the 35 one-fixed support triples",
        "All controls recover their supporting integers from a printed core alone.",
        files,
        184,
        extent=EXTENT,
        center=BOUND,
        target=SUPPORT,
        control_width=4e-12,
        target_widths=[WIDE / SCALE, NARROW / SCALE],
        sample="top 36 and 36 every 4900 per branch",
    )
    wall, cpu = time.monotonic(), time.process_time()
    models = [Triangles(Shell(k), k) for k in (0, 1)]
    controls = []
    for ref in cases:
        m = models[ref["branch"]]
        p, o = support_rows(m.g, np.array([ref["key"]]))
        grid = rel(pose(Path(ref["path"])))[TEMPLATE, :2]
        r = np.array(ref["rows"])
        t = np.r_[r[np.isin(r, FIX)], r[np.isin(r, FREE)]]
        high = ref["score"] * SCALE + 2e-6
        if ref["fixed_count"] == 2:
            values = sweep(
                p, o, t[None], high, 4e-6, 2e-6, np.ones((1, 1, 2)), grid[t[2]][None], center=BOUND
            )[0, 0]
        else:
            values = scan(p[0], o[0], t[None], high, 4e-6, 2e-6, grid)[0]
        controls.append(
            {
                "path": ref["path"],
                "fixed": ref["fixed_count"],
                "recovered": bool(values[5]),
                "primary": int(values[0]),
                "pairs": int(values[1]),
            }
        )
    print("controls", sum(c["recovered"] for c in controls), time.process_time() - cpu, flush=True)
    write_report(out / "controls.json", controls)
    assert all(c["recovered"] for c in controls)
    tests = []
    banks = [np.load(input_bank(k)) for k in (0, 1)]
    ids = [q for i in range(36) for q in (i, 2500 + 4900 * i)]
    for item in ids:
        if time.process_time() - cpu > 169:
            break
        for k, m in enumerate(models):
            p, o = support_rows(m.g, banks[k][[item]])
            d = scan(p[0], o[0], other(m), SUPPORT * SCALE, WIDE, NARROW)
            _, rows = order(m)
            a = sweep(p, o, rows, SUPPORT * SCALE, WIDE, NARROW, np.ones((1, 20, 2)), center=BOUND)[
                0
            ]
            tests.append(
                {
                    "branch": k,
                    "core_index": item,
                    "one_fixed": d[:, [1, 3]].sum(axis=0).tolist(),
                    "two_fixed": a[:, [1, 3]].sum(axis=0).tolist(),
                    "one_fixed_by_triple": d[:, [1, 3]].astype(int).tolist(),
                }
            )
        if len(tests) % 16 == 0:
            print("tests", len(tests), time.process_time() - cpu, flush=True)
            write_report(out / "progress.json", tests)
    write_report(
        out / "result.json",
        {
            "controls": controls,
            "records": tests,
            "triples": [other(m).tolist() for m in models],
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.monotonic() - wall,
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=RUNS / "r46b_double")
    main(parser.parse_args().out)
