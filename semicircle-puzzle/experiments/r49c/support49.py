"""One fixed support, two free integer centers and a conditional tangent density."""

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
from double46 import SOURCE, other
from paired import CORE, RUNS, rotations, sha256_file, write_report
from partition46 import Triangles
from pilot41 import SUPPORT, Shell, input_bank
from support46 import SCALE, TEMPLATE, support_rows
from support48 import ARC, ARCHIVE
from support48 import start as start48
from volume40 import curvature

HERE = Path("experiments/r49c")
OUT = RUNS / "r49c_supports"
FILES = [
    HERE / "support49.py",
    HERE.parent / "r48b/support48.py",
    HERE.parent / "r46b/double46.py",
    SOURCE,
]
WIDTH = 0.00035
BOUND = 0.8
TOP = 80000
NCORE = 720


def begin(out, method, hypothesis, cpu, wall, sources, **options):
    mark = start48(out, method, hypothesis, cpu, [*FILES, *sources], budget_wall_s=wall, **options)
    return mark, {
        "method": method,
        "hypothesis": hypothesis,
        "budget_cpu_s": cpu,
        "budget_wall_s": wall,
    }


def times(run):
    return {"cpu_s": time.process_time() - run[0][1], "wall_s": time.monotonic() - run[0][0]}


def expired(run, reserve=0):
    t = times(run)
    return any(t[k] + reserve >= run[1]["budget_" + k] for k in t)


def finish(out, run, **kwargs):
    write_report(out / "result.json", {**run[1], **times(run), **kwargs})


@lru_cache
def native():
    # The original loop knows both free points, radius and center at acceptance.
    # Emit these data into a bounded single-worker buffer.
    code = ARC.read_text()
    assert code.count("out[1]+=1;") == 1
    code = "static int used,capacity; static double *buffer;\n" + code.replace(
        "out[1]+=1;",
        """
      if(used<capacity) {
        double *row=buffer+10*used;
        row[0]=a; row[1]=b; row[2]=j;
        row[3]=p[b].x; row[4]=p[b].y; row[5]=point.x; row[6]=point.y;
        row[7]=root; row[8]=t.x; row[9]=t.y;
      }
      ++used;
      out[1]+=1;
    """,
    )
    code += SOURCE.read_text().replace('#include "arc46.cpp"', "")
    code += """
    extern "C" int capture(const Point *p, const Point *o,const int *rows, int n,
                          double high,double width,double cap,int size,double *record) {
       double stats[35*7]{};
       buffer=record; capacity=size; used=0;
       two(p,o,rows,n,high,width,width,256.,cap,nullptr,stats);
       buffer=nullptr;
       return used;
    }
    """
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "capture.so"
        subprocess.run(
            [
                "c++",
                "-std=c++17",
                "-march=native",
                "-O3",
                "-shared",
                "-fPIC",
                "-x",
                "c++",
                "-",
                "-o",
                path,
            ],
            check=True,
            input=code,
            text=True,
        )
        f = ctypes.CDLL(str(path)).capture
    a = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
    b = np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS")
    f.argtypes = [a, a, b, ctypes.c_int, *[ctypes.c_double] * 3, ctypes.c_int, a]
    f.restype = ctypes.c_int
    return f


def capture(m, key, high, width):
    p, o = support_rows(m.g, key[None])
    rows = np.ascontiguousarray(other(m), np.int32)
    assert rows.shape == (35, 3)
    dest = np.empty((20000, 10))
    while True:
        n = native()(
            np.ascontiguousarray(p),
            np.ascontiguousarray(o),
            rows,
            len(rows),
            high * SCALE,
            width,
            BOUND,
            len(dest),
            dest,
        )
        if n <= len(dest):
            return p[0], o[0], dest[:n]
        dest = np.empty((n, 10))


def moments(m, k, key, p, o, hits, tilts):
    g = m.g
    turn = rotations(float(key[0]))[0]
    theta = ((g.original[:, 2] + key[0] / SCALE + np.pi) % (2 * np.pi) - np.pi) * SCALE
    x = np.zeros((tilts, 15, 3))
    x[:, CORE, :2] = (
        key[1:9].reshape(4, 2) @ turn.T - (g.original[CORE, :2] - g.original[1, :2]) * SCALE
    )
    x[:, 9, 2] = key[9] - theta[9]
    x[:, 8, 2] = round(theta[8]) - theta[8]
    diff = theta[3] - theta[0]
    angle, price = np.array(g.penalties[1 if diff > 0 else -1][:tilts]).T
    x[:, 3, 2] = angle - diff
    x = x.reshape(tilts, 45)
    act = m.active
    rhs = g.b[act] - x @ g.a[act, :45].T
    assert act[0] == 0
    rhs[:, 0] -= price
    center = (hits[:, 8:10] - o) @ turn.T
    move = -center @ g.a[act, 45:47].T
    move[:, act >= 30] += (hits[:, 7] - g.model.state.radius * SCALE)[:, None]
    base = rhs * g.w[act]
    spatial = move * g.w[act]
    s = np.maximum(1e-10, spatial.sum(axis=1)[:, None] + base.sum(axis=1))
    soft = np.linalg.cholesky(curvature(g, k)).T @ g.modes.T / 400
    shift = np.column_stack([base, -x @ soft.T]) @ m.transfer.T
    shift0 = spatial @ m.transfer[:, :30].T
    normal = p - o
    tangent = normal[:, ::-1] * [-1, 1] / np.linalg.norm(normal, axis=1)[:, None]
    i, j = hits[:, 1:3].astype(int).T
    design = m.transfer
    mask = np.ones_like(spatial)
    ids = np.arange(len(i))
    mask[ids, np.searchsorted(act, 30 + i)] = 0
    mask[ids, np.searchsorted(act, 30 + j)] = 0

    def tangent_error(wall, xy):
        a = design[wall, :30] * mask
        avg = a.sum(axis=1) / 28
        t = ((xy - p[wall]) * tangent[wall]).sum(axis=1)
        d = (t - shift0[ids, wall])[:, None] - shift[:, wall].T + s * avg[:, None]
        return d, a - mask * avg[:, None], design[wall, 30:]

    dx, a, b = tangent_error(i, hits[:, 3:5])
    dy, c, d = tangent_error(j, hits[:, 5:7])

    def covariance(p, q, r, t):
        return (p * r).sum(axis=1)[:, None] * (s**2 / 870) + (q * t).sum(axis=1)[:, None] * (s / 58)

    xx = covariance(a, b, a, b) + 0.25
    xy = covariance(a, b, c, d)
    yy = covariance(c, d, c, d) + 0.25
    det = xx * yy - xy**2
    penalty = (yy * dx**2 + xx * dy**2 - 2 * xy * dx * dy) / det
    score = 28 * np.log(s) + np.log(m.w[i] * m.w[j])[:, None] - 0.5 * (np.log(det) + penalty)
    return score, s, penalty


def propose(m, k, index, key, high, tilts=3):
    p, o, hits = capture(m, key, high, WIDTH)
    if len(hits) == 0:
        return np.empty((0, 15)), 0
    score, budget, penalty = moments(m, k, key, p, o, hits, tilts)
    levels = np.argsort(-score.ravel(), kind="stable")
    ix, t = np.divmod(levels, tilts)
    return np.column_stack(
        [np.full(len(ix), index), t, hits[ix], score[ix, t], budget[ix, t], penalty[ix, t]]
    ), len(hits)


def match(m, ref):
    key = np.array(ref["key"])
    a, n = propose(m, ref["branch"], 0, key, ref["score"] + 2e-12)
    z = rel(pose(Path(ref["path"])))
    idx = (np.sort(a[:, 2:5], axis=1) == ref["rows"]).all(axis=1) & (a[:, 1] == ref["tilt"])
    for j in (0, 1):
        body = TEMPLATE[a[:, 3 + j].astype(int)]
        idx &= (a[:, 5 + 2 * j : 7 + 2 * j] == z[body, :2]).all(axis=1)
    loc = np.flatnonzero(idx)
    if len(loc) != 1:
        raise ValueError("Missing or duplicated control")
    return {
        "reference": ref,
        "row": a[loc[0]].tolist(),
        "support_hits": n,
        "rank": int(loc[0] + 1),
        "choices": len(a),
    }


def main(out):
    refs = [r for r in json.loads(ARCHIVE.read_bytes())["cases"] if r["fixed_count"] == 1]
    method = "Joint integer wall proposals ranked by conditional tangent covariance"
    hypothesis = (
        "All seven controls appear in the first percentile of their own core at their own score."
    )
    run = begin(
        out,
        method,
        hypothesis,
        235,
        350,
        [ARCHIVE, input_bank(0), input_bank(1), *[Path(r["path"]) for r in refs]],
        radius=SUPPORT,
        width=WIDTH,
        cap=BOUND,
        core_count_per_chart=NCORE,
        tilts=3,
        save=TOP,
    )
    models = [Triangles(Shell(k), k) for k in (0, 1)]
    controls = [match(models[r["branch"]], r) for r in refs]
    write_report(out / "controls.json", controls)
    print([(x["rank"], x["choices"]) for x in controls], flush=True)
    banks = [np.load(input_bank(k)) for k in (0, 1)]
    levels = [np.empty((0, 15)) for _ in banks]
    hits = [0, 0]
    for index in range(NCORE):
        for k, m in enumerate(models):
            tasks, n = propose(m, k, index, banks[k][index], SUPPORT)
            hits[k] += n
            # Keep at least one full block worth of choices from each core.
            levels[k] = np.vstack([levels[k], tasks[:1024]])
            if len(levels[k]) > TOP + 40000:
                levels[k] = levels[k][np.argpartition(-levels[k][:, 12], TOP)[:TOP]]
        if (index + 1) % 80 == 0:
            print(index + 1, hits, times(run), flush=True)
        if expired(run, 6):
            break
    summaries = []
    for k, all_tasks in enumerate(levels):
        rows = all_tasks[np.argsort(-all_tasks[:, 12], kind="stable")[:TOP]]
        path = out / f"tasks{k}.npy"
        np.save(path, rows)
        summaries.append(
            {
                "branch": k,
                "cores": index + 1,
                "hits": hits[k],
                "saved": len(rows),
                "sha256": sha256_file(path),
                "distinct_in_top_10k": len(np.unique(rows[:10000, 0])),
                "top_tilts": np.bincount(rows[:10000, 1].astype(int)).tolist(),
            }
        )
    finish(out, run, records=summaries, control_ranks=[q["rank"] for q in controls])
    print(summaries, times(run))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=OUT)
    main(parser.parse_args().out)
