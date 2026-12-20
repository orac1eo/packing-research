"""Translate each absolute box into bounded relative motions with range constraints."""

import argparse
import json
import subprocess
import tempfile
import time
from hashlib import sha256
from pathlib import Path

import numpy as np
from _ledger import now_utc
from bounds26 import LEADER, ROOT, dual_rows, encode, system
from box import CONTROL, digest
from proof import save, timing

SLOPES = ROOT / "r34a_slopes/result.json"
CODE = Path("experiments/r34/domain.cpp")
FRAMES = (0, 172, 229, 345)


def extra(frame):
    rows = []
    costs = []
    for i, j, (x, y, h, t), rhs, minimum, _ in json.loads(SLOPES.read_bytes())["cases"][str(frame)]:
        assert (i, j) == (0, 3) and minimum > 2 * 10**46
        row = np.zeros(45, dtype=np.int64)
        row[:3] = (x, y, h)
        row[9:12] = (-x, -y, t)
        rows.append(row)
        costs.append(rhs)
    return np.array(rows), np.array(costs, dtype=np.int64)


def prepare(frame, target=LEADER, strengthened=True):
    a, b, k = system(frame, target)
    if strengthened:
        rows, costs = extra(frame)
        a, b = np.vstack((a, rows)), np.r_[b, costs]
    return (*dual_rows(a, b, k), k)


def solve(exe, sys, width, absolute, limit):
    a, b, k = sys
    caps = k.clip(max=width)
    if absolute:
        caps.reshape(-1, 3)[:, :2] = np.minimum(2 * width, k.reshape(-1, 3)[:, :2])
    assert np.max(np.abs(a)) < 10**15 and np.max(np.abs(b)) < 10**15
    assert width <= 7 and (not absolute or width <= 4)
    data = encode(a, b, caps)
    span = 2 * width if absolute else 0
    row = {
        "width": width,
        "span": span,
        "rows": len(b),
        "sha256": sha256(data.encode()).hexdigest(),
    }
    t, cpu = time.monotonic(), timing()
    try:
        result = subprocess.check_output(
            [exe, str(span)], text=True, input=data, timeout=limit
        ).split()
        n, ok = map(int, result[:2])
        row.update(nodes=n, status="admitted" if ok else "excluded")
        if ok:
            v = np.array(list(map(int, result[2:])))
            assert v.shape == (45,) and (abs(v) <= caps).all() and (a @ v <= b).all()
            assert not span or np.ptp(v.reshape(-1, 3)[:, :2], axis=0).max() <= span
            row["witness"] = v.tolist()
    except subprocess.TimeoutExpired:
        row["status"] = "limited"
    row.update(cpu_s=timing() - cpu, wall_s=time.monotonic() - t)
    return row


def build(directory):
    exe = Path(directory) / "domain"
    subprocess.run(["c++", "-std=c++17", "-O3", "-march=native", CODE, "-o", exe], check=True)
    return exe


def main(frame, out, control):
    out.mkdir()
    budget = 180 if control else 160
    files = [
        CODE,
        SLOPES,
        Path("experiments/r34/run34.py"),
        ROOT / f"r26a_{frame}/cuts.json",
        Path("experiments/r26/bounds26.py"),
        Path("experiments/r17c/proof.py"),
    ]
    save(
        out / "manifest.json",
        {
            "seed": "deterministic",
            "frame": frame,
            "created_utc": now_utc(),
            "threads": 1,
            "budget_s": budget,
            "control": control,
            "target": LEADER,
            "method": "Relative pose domains with a common center range",
            "hypothesis": "Additional discrete slopes allow joint exclusion with all bodies free",
            "sources": {str(f): digest(f) for f in files},
        },
    )
    start, cpu = time.monotonic(), timing()
    records = {}
    with tempfile.TemporaryDirectory() as tmp:
        exe = build(tmp)

        def test(name, model, k, absolute, seconds):
            left = budget - (time.monotonic() - start) - 2
            if left < 1:
                return
            r = solve(exe, model, k, absolute, min(left, seconds))
            records[name] = r
            save(out / f"{name}.json", r)
            print(frame, name, r, flush=True)

        if control:
            test("control", prepare(frame, CONTROL), 4, False, 12)
            test("baseline", prepare(frame, strengthened=False), 4, False, 18)
        model = prepare(frame)
        if control:
            test("strengthened", model, 4, False, 18)
        else:
            test("absolute4", model, 4, True, 90)
            for k in (5, 6, 7):
                test(f"relative{k}", model, k, False, 60)
    save(
        out / "result.json",
        {"cases": records, "wall_s": time.monotonic() - start, "cpu_s": timing() - cpu},
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("frame", type=int, choices=FRAMES)
    parser.add_argument("out", type=Path)
    parser.add_argument("--control", action="store_true")
    args = parser.parse_args()
    main(args.frame, args.out, args.control)
