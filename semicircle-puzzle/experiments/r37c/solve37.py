"""Test all small joint corrections using necessary conditions on the printed grid."""

import json
import tempfile
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
from bounds26 import dual_rows
from box import CONTROL
from cuts import CONTROL_FILE, FAILED, LEADER, OUT, K, digest, now_utc, poses, save, timing
from proof import instance
from run34 import CODE, build, prepare, solve
from tilt34 import check

DEST = Path("experiments/runs/r37c_domain")
CERT = OUT / "certificate.json"


def projected(replay=False):
    cert = json.loads(CERT.read_bytes())
    grid = poses(FAILED)
    assert cert["width"] == K
    rows = instance(grid, cert, Fraction(LEADER), replay)
    data = [list(map(int, line.split())) for line in rows.splitlines()[15:]]
    for i, j, (a, b, c, e), cap, minimum, _ in cert["extra"]:
        assert (i, j) == (0, 3)
        if replay and check(grid[i], grid[j], [a, b, c, e], cap) != minimum:
            raise ValueError("Bad tilt check")
        data.append([2, cap, i, a, b, c, j, -a, -b, e])
    mat = np.zeros((len(data), 45), dtype=np.int64)
    rhs = np.zeros(len(data), dtype=np.int64)
    for idx, (n, b, *coeff) in enumerate(data):
        for i, x, y, t in np.array(coeff).reshape(n, 4):
            mat[idx, 3 * i : 3 * i + 3] = (x, y, t)
        rhs[idx] = b + K * (abs(mat[idx, ::3].sum()) + abs(mat[idx, 1::3].sum()))
    mat[:, 3:5] = 0
    assert not mat[:, 26].any()
    caps = np.tile([2 * K, 2 * K, K], 15)
    caps[[3, 4, 26]] = 0
    return mat, rhs, caps


def run():
    DEST.mkdir()
    start, cpu = time.monotonic(), timing()
    save(
        DEST / "manifest.json",
        {
            "hypothesis": "No local integer repair reaches the leading radius in the ideal polygon model.",
            "method": "Certified area cuts and balanced wall constraints with domain propagation",
            "budget_cpu_s": 126,
            "seed": "deterministic",
            "started": now_utc(),
            "leader": LEADER,
            "sources": {
                str(f): digest(f)
                for f in [FAILED, CONTROL_FILE, CERT, CODE, Path("experiments/r37c/solve37.py")]
            },
        },
    )
    stats = {}
    try:
        with tempfile.TemporaryDirectory() as tmp:
            exe = build(tmp)
            control = solve(exe, prepare(0, CONTROL), 1, False, 5)
            assert control["status"] == "admitted"
            stats["positive"] = control
            a, b, k = projected()
            model = (*dual_rows(a, b, k), k)
            for w, absolute, limit in [
                (3, True, 15),
                (4, True, 45),
                (5, False, 39),
                (6, False, 42),
            ]:
                cap = min(limit, 121 - (timing() - cpu))
                if cap < 1:
                    break
                key = ("absolute" if absolute else "relative") + str(w)
                stats[key] = solve(exe, model, w, absolute, cap)
                print(key, stats[key], flush=True)
                save(DEST / f"{key}.json", stats[key])
    finally:
        stats.update(cpu_s=timing() - cpu, wall_s=time.monotonic() - start)
        save(DEST / "result.json", stats)


if __name__ == "__main__":
    run()
