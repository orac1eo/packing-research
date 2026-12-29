"""Check exact rank coverage, positive support geometry and historical recovery."""

import argparse
import json
import time
from pathlib import Path

import numpy as np
from _ledger import now_utc
from paired import RUNS, sha256_file, write_report
from partition46 import Triangles
from pilot41 import SUPPORT, Shell, input_bank
from runner50 import HERE, MARGIN, SOURCES, WIDTH, inputs
from support46 import FIX, SCALE, row_radii, support_rows
from support48 import sweep

CONTROL = RUNS / "r48b_corrected/controls.json"


def files(k, arm):
    latest = RUNS / f"r50{arm}_s{5001 + 'abc'.index(arm) * 10 + k}"
    if arm == "a":
        return [
            inputs(k, arm)[0],
            RUNS / "r48b_pilot/visited.npy",
            RUNS / f"r49b_s{4911 + k}/visited.npy",
            latest / "visited.npy",
        ]
    if arm == "b":
        return [*inputs(k, arm), latest / "visited.npy"]
    return [latest / "proposals.npy", latest / "visited.npy"]


def coverage(k, arm):
    task, *visits = files(k, arm)
    n = len(np.load(task, mmap_mode="r"))
    totals = []
    for src in visits:
        visited = np.load(src)
        if visited.ndim == 2:
            visited = visited[visited[:, 0] == k, 1]
        totals.append(visited)
    flat = np.concatenate(totals)
    if (
        not np.issubdtype(flat.dtype, np.integer)
        or len(np.unique(flat)) != len(flat)
        or (flat < 0).any()
        or (flat >= n).any()
    ):
        raise ValueError("Non-integral, repeated or out-of-range proposal")
    return {
        "branch": k,
        "arm": arm,
        "proposed": n,
        "counts": list(map(len, totals)),
        "remaining": n - len(flat),
    }


def controls(m, k):
    results = []
    for case in json.loads(CONTROL.read_bytes()):
        ref = case["reference"]
        if ref["branch"] != k:
            continue
        key = np.array([ref["key"] + [ref["tilt"], 0]])
        _, triples, hits, _, _ = sweep(m, key, ref["score"] + MARGIN, WIDTH)
        matches = (np.sort(triples, axis=1) == ref["rows"]).all(axis=1)
        matches &= (hits[:, :2] == case["row"][5:7]).all(axis=1)
        results.append(
            {
                "path": ref["path"],
                "branch": k,
                "delta": ref["pinned_difference"],
                "hits": int(matches.sum()),
            }
        )
    return results


def crosscheck(m, k):
    rows = np.load(files(k, "c")[0])
    np.testing.assert_array_equal(rows[:, 1], np.tile(np.arange(6), len(rows) // 6))
    raw = rows[::6]
    rest = np.arange(13) != 1
    np.testing.assert_array_equal(rows[:, rest], np.repeat(raw[:, rest], 6, axis=0))
    bank = np.load(input_bank(k))
    ids = raw[:, 0].astype(int)
    triples = raw[:, 2:5].astype(int)
    p, origin = support_rows(m.g, bank[ids])
    x = np.arange(len(raw))
    np.testing.assert_array_equal(raw[:, 5:7], np.rint(raw[:, 5:7]))
    p[x, triples[:, 2]] = raw[:, 5:7]
    center = raw[:, 8:10]
    vectors = p - center[:, None, :]
    diff = np.linalg.norm(vectors, axis=2) + row_radii() - raw[:, 7, None]
    error = np.abs(diff[x[:, None], triples]).max(initial=0)
    assert error < 2e-7 and diff[:, FIX].max(initial=0) < 2e-7
    a = vectors[x[:, None], triples]
    b = np.roll(a, -1, axis=1)
    cross = a[:, :, 0] * b[:, :, 1] - a[:, :, 1] * b[:, :, 0]
    assert ((cross * cross[:, 0:1]) > 0).all()
    shift = np.linalg.norm(center - origin, axis=1)
    assert shift.max(initial=0) <= 32
    offset = raw[:, 7] - (SUPPORT + MARGIN) * SCALE
    assert (offset <= 0).all() and (offset >= -WIDTH - 1e-9).all()
    return {
        "branch": k,
        "hits": len(raw),
        "cores": len(np.unique(ids)),
        "bank_size": len(bank),
        "physical_radius_below_leader": int((raw[:, 7] < SUPPORT * SCALE).sum()),
        "max_support_error_steps": float(error),
        "max_translation_steps": float(shift.max(initial=0)),
    }


def run(out):
    out.mkdir()
    start, cpu = time.monotonic(), time.process_time()
    sources = [
        *SOURCES,
        HERE / "check50.py",
        CONTROL,
        *[input_bank(k) for k in (0, 1)],
        *[p for k in (0, 1) for arm in "abc" for p in files(k, arm)],
    ]
    write_report(
        out / "manifest.json",
        {
            "started": now_utc(),
            "budget_cpu_s": 110,
            "method": "Union of task identifiers and physical support residuals",
            "hypothesis": "The union covers all saved proposals and a half-picounit upper margin recovers all eight known two-fixed controls.",
            "inputs": {str(p): sha256_file(p) for p in sources},
        },
    )
    counts = [coverage(k, arm) for k in (0, 1) for arm in "abc"]
    geometry = []
    replay = []
    for k in (0, 1):
        model = Triangles(Shell(k), k)
        geometry.append(crosscheck(model, k))
        replay.extend(controls(model, k))
    result = {
        "coverage": counts,
        "geometry": geometry,
        "controls": replay,
        "wall_s": time.monotonic() - start,
        "cpu_s": time.process_time() - cpu,
    }
    write_report(out / "result.json", result)
    print(result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=RUNS / "r50d_check")
    run(parser.parse_args().out)
