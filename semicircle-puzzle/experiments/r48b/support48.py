"""Rank discrete third centers from a sweep of the two-fixed support triangles."""

import argparse
import ctypes
import json
import subprocess
import tempfile
import time
from functools import lru_cache
from pathlib import Path

import numpy as np
from arc46 import CPP as ARC
from audit45 import declare, pose
from control import rel
from paired import RUNS, rotations, sha256_file, write_report
from partition46 import Triangles, slack
from pilot41 import SUPPORT, Shell, input_bank
from rank46 import order
from support46 import CONTROL, SCALE, TEMPLATE, support_rows

HERE = Path("experiments/r48b")
OUT = RUNS / "r48b_corrected"
ARCHIVE = CONTROL / "result.json"
SOURCES = [
    HERE / "support48.py",
    ARC,
    *[HERE.parent / "r46b" / f"{name}46.py" for name in ["arc", "partition", "rank", "support"]],
]
CAP = 32
KEEP = 80000
WIDTH = 0.002


def start(out, method, hypothesis, budget, files, **kw):
    declare(out, method, hypothesis, [*SOURCES, *files], budget, **kw)
    return time.monotonic(), time.process_time()


def finish(out, mark, method, hypothesis, **kw):
    write_report(
        out / "result.json",
        dict(
            **kw,
            method=method,
            hypothesis=hypothesis,
            cpu_s=time.process_time() - mark[1],
            wall_s=time.monotonic() - mark[0],
        ),
    )


@lru_cache
def native(cap=CAP):
    # Retain the hit coordinates inside the unchanged R46 acceptance loop.
    text = ARC.read_text()
    assert text.count("out[1]+=1;") == 1
    text = text.replace(
        "out[1]+=1;",
        """
        if(out[1]<32) {
            double *row=out+7+5*int(out[1]);
            row[0]=point.x; row[1]=point.y; row[2]=root; row[3]=t.x; row[4]=t.y;
        }
        out[1]+=1;
    """,
    ).replace("out+7*(i*n+t)", "out+167*(i*n+t)")
    text = text.replace("out[1]<32", f"out[1]<{cap}").replace("out+167*", f"out+{7 + cap * 5}*")
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "hits.so"
        subprocess.run(
            [
                "c++",
                "-std=c++17",
                "-O3",
                "-march=native",
                "-fPIC",
                "-shared",
                "-x",
                "c++",
                "-",
                "-o",
                path,
            ],
            input=text,
            text=True,
            check=True,
        )
        f = ctypes.CDLL(str(path)).arcs
    ptr = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    i32 = np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS")
    f.argtypes = [
        ctypes.c_int,
        ptr,
        ptr,
        i32,
        ctypes.c_int,
        *[ctypes.c_double] * 5,
        ptr,
        ctypes.c_void_p,
        ptr,
    ]
    f.restype = None
    return f


def sweep(m, keys, high, width, cap=CAP):
    _, triples = order(m)
    points, origin = support_rows(m.g, keys)
    n = len(triples)
    out = np.zeros((len(keys), n, 7 + 5 * cap))
    native(cap)(
        len(keys),
        np.ascontiguousarray(points),
        np.ascontiguousarray(origin),
        np.ascontiguousarray(triples, np.int32),
        n,
        high * SCALE,
        width,
        width,
        256,
        32,
        np.ones((len(keys), n, 2)),
        None,
        out,
    )
    counts = out[:, :, 1].astype(int)
    overflow = np.flatnonzero((counts > cap).any(axis=1))
    if len(overflow):
        assert cap == CAP
        counts[overflow] = 0
    i, j, k = np.nonzero(np.arange(cap) < counts[:, :, None])
    hits = out[:, :, 7:].reshape(-1, n, cap, 5)[i, j, k]
    rows = triples[j]
    f = rows[:, 2]
    normal = points[i, f] - origin[i]
    tangent = normal[:, ::-1] * [-1, 1] / np.linalg.norm(normal, axis=1)[:, None]
    offset = ((hits[:, :2] - points[i, f]) * tangent).sum(axis=1)
    for z in overflow:
        ix, r, h, d, _ = sweep(m, keys[[z]], high, width, 514)
        i = np.r_[i, ix + z]
        rows = np.vstack([rows, r])
        hits = np.vstack([hits, h])
        offset = np.r_[offset, d]
    return i, rows, hits, offset, origin


def candidates(m, keys, begin):
    g = m.g
    i, rows, hits, d, origin = sweep(m, keys, SUPPORT, WIDTH)
    f = rows[:, 2]
    rot = rotations(keys[:, 0].astype(float))
    center = ((hits[:, None, 3:5] - origin[i, None, :]) @ rot[i].transpose(0, 2, 1))[:, 0]
    base = keys.copy()
    base[:, 10] = 0
    _, b = slack(g, base, SUPPORT)
    s = b[i] + center @ m.c - (SUPPORT * SCALE - hits[:, 2]) * m.rate
    norm2 = (m.transfer[:, 30:] ** 2).sum(axis=1)[f]
    sign = (
        np.diff(
            ((g.original[[0, 3], 2] + keys[:, 0, None] / SCALE + np.pi) % (2 * np.pi)), axis=1
        ).ravel()
        > 0
    ).astype(int)
    choices = np.array([g.penalties[-1], g.penalties[1]])[:, :6]
    penalty = choices[:, :, 1] * g.w[0] + choices[:, :, 0] * (g.w[m.active] @ g.a[m.active, 11])
    price = penalty - penalty[:, 0:1]
    budget = np.maximum(1e-8, s[:, None] - price[sign[i]])
    variance = 1 + budget * norm2[:, None] / 60
    merit = (
        29 * np.log(budget)
        + np.log(m.w[f, None])
        - 0.5 * (np.log(variance) + d[:, None] ** 2 / variance)
    )
    idx, tilt = np.nonzero(merit > np.max(merit) - 20)
    return np.column_stack(
        (begin + i[idx], tilt, rows[idx], hits[idx], merit[idx, tilt], d[idx], budget[idx, tilt])
    ), len(i)


def match(m, ref):
    key = np.array([ref["key"] + [ref["tilt"], 0]])
    _i, rows, hits, d, _ = sweep(m, key, ref["score"] + 2e-12, 4e-6)
    p = rel(pose(Path(ref["path"])))
    mask = (np.sort(rows, axis=1) == ref["rows"]).all(axis=1)
    mask &= (hits[:, :2] == p[TEMPLATE[rows[:, 2]], :2]).all(axis=1)
    assert int(mask.sum()) == 1
    a = int(np.argmax(mask))
    return np.r_[0, ref["tilt"], rows[a], hits[a], 0, d[a], 0]


def run(out):
    method = "Two fixed walls and an integer third wall over a 2e-9 radius band"
    hypothesis = "The recorded arc coordinates recover all eight two-fixed control triples."
    refs = [r for r in json.loads(ARCHIVE.read_bytes())["cases"] if r["fixed_count"] == 2]
    mark = start(
        out,
        method,
        hypothesis,
        125,
        [ARCHIVE, input_bank(0), input_bank(1), *[Path(r["path"]) for r in refs]],
        width_steps=WIDTH,
        target=SUPPORT,
        top=KEEP,
        tilts=6,
        hit_capacity=CAP,
        overflow_capacity=514,
    )
    models = [Triangles(Shell(k), k) for k in (0, 1)]
    controls = [{"reference": r, "row": match(models[r["branch"]], r).tolist()} for r in refs]
    write_report(out / "controls.json", controls)
    print("matched", len(controls), flush=True)
    blocks = [np.load(input_bank(k)) for k in (0, 1)]
    records = []
    for k, m in enumerate(models):
        top = np.empty((0, 13))
        bank = blocks[k]
        tested = 0
        hits = 0
        limit = 60 if k == 0 else 118
        for begin in range(0, len(bank), 1024):
            if time.process_time() - mark[1] > limit:
                break
            part = bank[begin : begin + 1024]
            a, n = candidates(m, part, begin)
            tested += len(part)
            hits += n
            top = np.vstack([top, a])
            if len(top) > 2 * KEEP:
                top = top[np.argpartition(-top[:, 10], KEEP)[:KEEP]]
        top = top[np.argsort(-top[:, 10], kind="stable")[:KEEP]]
        dest = out / f"tasks{k}.npy"
        np.save(dest, top)
        record = {
            "branch": k,
            "tested": tested,
            "hits": hits,
            "kept": len(top),
            "top_10k_distinct_cores": len(np.unique(top[:10000, 0])),
            "top_10k_by_tilt": np.bincount(top[:10000, 1].astype(int)).tolist(),
            "top_10k_by_wall": np.bincount(top[:10000, 4].astype(int)).tolist(),
            "sha256": sha256_file(dest),
        }
        records.append(record)
        print(record, time.process_time() - mark[1], flush=True)
        finish(out, mark, method, hypothesis, controls=len(controls), records=records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=OUT)
    run(parser.parse_args().out)
