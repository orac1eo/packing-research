"""Enumerate certified subboxes with exact conditional projections."""

import argparse
import json
import subprocess
import tempfile
import time
from hashlib import sha256
from pathlib import Path

from _ledger import now_utc
from bounds26 import LEADER, ROOT, dual_rows, encode, np, system
from box import CONTROL, digest
from trial import build, timing


def absolute(a, b, k, w):
    result = a.copy()
    # Reverse the relative coordinate substitution.
    for j in (0, 1):
        result[:, 3 + j] = -result[:, j::3].sum(axis=1)
    bounds = np.full_like(k, w)
    bounds[26] = 0
    return result, b, bounds


def solve(exe, system, limit):
    a, b, k = system
    assert max(abs(a).max(), abs(b).max()) <= 10**14
    assert (a.reshape(-1, 15, 3) != 0).any(axis=2).sum() <= 768
    data = encode(a, b, k)
    start, cpu = time.monotonic(), timing()
    record = {"sha256": sha256(data.encode()).hexdigest()}
    try:
        output = subprocess.check_output([exe], text=True, input=data, timeout=limit).splitlines()
        nodes, ok = map(int, output[0].split())
        record.update(
            nodes=nodes, witness=output[1:] if ok else None, status="admitted" if ok else "excluded"
        )
    except subprocess.TimeoutExpired:
        record.update(status="limited")
    return record | {"wall_s": time.monotonic() - start, "cpu_s": timing() - cpu}


def main(frame, out, retry):
    out.mkdir()
    start, cpu = time.monotonic(), timing()
    files = [Path("experiments/r26") / n for n in ("trial.py", "close.py", "bounds26.py")]
    files.extend([Path("experiments/r17c/branch.cpp"), ROOT / f"r26a_{frame}/cuts.json"])
    config = {
        "retry": retry,
        "created_utc": now_utc(),
        "frame": frame,
        "seed": "deterministic",
        "budget_cpu_s": 600,
        "shared": "r26b",
        "target": LEADER,
        "control": CONTROL,
        "sources": {str(p): digest(p) for p in files},
    }
    (out / "manifest.json").write_text(json.dumps(config, indent=2) + "\n")
    result = {}
    with tempfile.TemporaryDirectory() as tmp:
        exe = build(tmp)
        a, b, k = system(frame)
        a, b = dual_rows(a, b, k)
        if frame == 0 and not retry:
            x, y, d = system(0, CONTROL)
            x, y = dual_rows(x, y, d)
            assert min(y) >= 0
            result["control"] = solve(exe, (x, y, d.clip(max=3)), 3)
        cases = (
            ("relative4", (a, b, k.clip(max=4)), 6),
            ("relative5", (a, b, k.clip(max=5)), 10),
            ("relative6", (a, b, k.clip(max=6)), 12),
        )
        if retry:
            cases = (
                ("absolute4", absolute(a, b, k, 4), 21),
                ("relative4", (a, b, k.clip(max=4)), 16),
                ("relative7", (a, b, k.clip(max=7)), 12),
            )
        for label, case, limit in cases:
            result[label] = solve(exe, case, limit)
            print(frame, label, result[label]["status"], result[label].get("nodes"), flush=True)
            result.update(wall_s=time.monotonic() - start, cpu_s=timing() - cpu)
            (out / "result.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("frame", type=int)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--retry", action="store_true")
    args = parser.parse_args()
    main(args.frame, args.out or ROOT / f"r26b_{args.frame}", args.retry)
