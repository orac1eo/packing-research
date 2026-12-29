"""Grid-scale third-wall search with exact two-circle centers and a scalar sweep."""

import argparse
import ctypes
import json
import subprocess
import tempfile
import time
from functools import lru_cache
from pathlib import Path

import numpy as np
from audit45 import pose
from control import rel
from paired import RUNS, write_report
from pilot41 import Shell
from support46 import ARCHIVE, CONTROL, FIX, FREE, HERE, SCALE, TEMPLATE, declare, support_rows

CPP = HERE / "arc46.cpp"
EXTENT = 256
CENTER = 32
OUT = RUNS / "r46b_arcs"


@lru_cache
def native():
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "arc.so"
        subprocess.run(
            ["c++", "-std=c++17", "-O3", "-march=native", "-fPIC", "-shared", CPP, "-o", path],
            check=True,
        )
        f = ctypes.CDLL(str(path)).arcs
    a = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    b = np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS")
    f.argtypes = [
        ctypes.c_int,
        a,
        a,
        b,
        ctypes.c_int,
        *[ctypes.c_double] * 5,
        a,
        ctypes.c_void_p,
        a,
    ]
    f.restype = None
    return f


def sweep(
    points,
    origins,
    triples,
    high,
    width,
    inner,
    moments,
    expected=None,
    extent=EXTENT,
    center=CENTER,
):
    p = np.ascontiguousarray(points, float)
    o = np.ascontiguousarray(origins, float)
    t = np.ascontiguousarray(triples, np.int32)
    m = np.ascontiguousarray(moments, float)
    count = len(p)
    if p.shape != (count, 11, 2) or o.shape != (count, 2):
        raise ValueError("Incorrect wall dimensions")
    if t.shape != (len(t), 3) or (t < 0).any() or (t >= 11).any():
        raise ValueError("Invalid support triple")
    if m.shape != (count, len(t), 2) or (m[:, :, 1] <= 0).any() or not np.isfinite(m).all():
        raise ValueError("Invalid tangential moments")
    ptr = None
    if expected is not None:
        e = np.ascontiguousarray(expected, float)
        if e.shape != (count, 2):
            raise ValueError("Invalid control point")
        ptr = e.ctypes.data
    data = np.zeros((count, len(t), 7))
    native()(count, p, o, t, len(t), high, width, inner, extent, center, m, ptr, data)
    return data


def run(out: Path):
    cases = json.loads((CONTROL / "result.json").read_bytes())["cases"]
    declare(
        out,
        "Retain the exact third supporting center in a four-picounit band",
        "The true support survives each control at its own pinned score plus or minus 2e-12.",
        [
            CONTROL / "result.json",
            ARCHIVE,
            CPP,
            HERE / "arc46.py",
            *[Path(r["path"]) for r in cases],
        ],
        32,
        extent=EXTENT,
        center=CENTER,
    )
    wall, cpu = time.monotonic(), time.process_time()
    models = [Shell(k) for k in (0, 1)]
    records = []
    for r in cases:
        k = r["branch"]
        g = models[k]
        grid = rel(pose(Path(r["path"])))[TEMPLATE, :2]
        p, origin = support_rows(g, np.array([r["key"]]))
        rows = np.array(r["rows"])
        fixed = rows[np.isin(rows, FIX)]
        free = rows[np.isin(rows, FREE)]
        if len(fixed) == 1:
            p[:, free[0]] = grid[free[0]]
        triple = np.r_[fixed, free][None]
        high = r["score"] * SCALE + 2e-6
        d = sweep(p, origin, triple, high, 4e-6, 2e-6, np.ones((1, 1, 2)), grid[free[-1]][None])[
            0, 0
        ]
        records.append(
            {
                "path": r["path"],
                "fixed": len(fixed),
                "hits": int(d[1]),
                "recovered": bool(d[5]),
                "offset_steps": float(d[6]),
            }
        )
    print(sum(r["recovered"] for r in records), len(records), flush=True)
    write_report(
        out / "result.json",
        {"records": records, "wall_s": time.monotonic() - wall, "cpu_s": time.process_time() - cpu},
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=OUT)
    run(parser.parse_args().out)
