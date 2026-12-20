"""Lower-bound the number of moved bodies under simultaneous absolute shifts."""

import json
import subprocess
import tempfile
import time
from hashlib import sha256
from pathlib import Path

import numpy as np
from bounds26 import dual_rows, encode
from cuts import CONTROL_FILE, FAILED, LEADER, K, digest, now_utc, save, timing
from run34 import CODE, CONTROL, prepare
from solve37 import CERT, projected

OUT = Path("experiments/runs/r37c_cardinality")
EXTENSION = Path("experiments/r37c/cardinality.inc")


def compile_solver(exe):
    edits = [
        ("int span = 0;", "int span = 0, movement_limit = 15;"),
        ("span=std::stoi(argv[1]);", "movement_limit=std::stoi(argv[1]);"),
        ("int body=-1;", EXTENSION.read_text() + "\n    int body=-1;"),
    ]
    source = CODE.read_text()
    for a, b in edits:
        assert source.count(a) == 1
        source = source.replace(a, b)
    subprocess.run(
        ["c++", "-O3", "-std=c++17", "-march=native", "-x", "c++", "-", "-o", exe],
        input=source,
        text=True,
        check=True,
    )


def absolute(matrix, rhs, bounds):
    """Substitute the difference from body 1 in both components of every center."""
    assert not matrix[:, 3:5].any()
    a = matrix.copy()
    a[:, 3] = -matrix[:, ::3].sum(axis=1)
    a[:, 4] = -matrix[:, 1::3].sum(axis=1)
    k = bounds.clip(max=K)
    k[3:5] = K
    assert abs(a).max() < 10**15 and abs(rhs).max() < 10**15
    return a, rhs, k


def search(exe, model, limit, timeout):
    a, b, k = model
    data = encode(a, b, k)
    record = {"movement_limit": limit, "sha256": sha256(data.encode()).hexdigest()}
    start = timing()
    try:
        fields = subprocess.check_output(
            [exe, str(limit)], input=data, text=True, timeout=timeout
        ).split()
        nodes, found = map(int, fields[:2])
        record.update(nodes=nodes, status="admitted" if found else "excluded")
        if found:
            v = np.array(list(map(int, fields[2:])))
            assert (abs(v) <= k).all() and (a @ v <= b).all()
            assert (v.reshape(-1, 3) != 0).any(axis=1).sum() <= limit
            record["witness"] = v.tolist()
    except subprocess.TimeoutExpired:
        record.update(status="limited")
    record["cpu_s"] = timing() - start
    return record


def run():
    start, cpu = time.monotonic(), timing()
    OUT.mkdir()
    budget = 225 - sum(
        json.loads((OUT.parent / f"r37c_{tag}" / "result.json").read_bytes())["cpu_s"]
        for tag in ("domain", "cuts")
    )
    save(
        OUT / "manifest.json",
        {
            "hypothesis": "At least six bodies must move in any width-seven repair of frame 9353.",
            "method": "Absolute pose projection with an integer movement budget",
            "budget_cpu_s": budget,
            "seed": "deterministic",
            "started": now_utc(),
            "leader": LEADER,
            "sources": {
                str(f): digest(f)
                for f in [
                    FAILED,
                    CONTROL_FILE,
                    CERT,
                    CODE,
                    EXTENSION,
                    Path("experiments/r37c/cardinality.py"),
                    Path("experiments/r37c/solve37.py"),
                ]
            },
        },
    )
    rows = {}
    try:
        with tempfile.TemporaryDirectory() as tmp:
            exe = Path(tmp) / "support"
            compile_solver(exe)
            rows["control"] = search(exe, absolute(*prepare(0, CONTROL)), 0, 4)
            assert rows["control"]["status"] == "admitted"
            a, b, k = projected()
            model = absolute(*dual_rows(a, b, k), k)
            for limit in (3, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15):
                left = budget - (timing() - cpu) - 2
                if left < 1:
                    break
                r = search(exe, model, limit, left)
                print(r, flush=True)
                rows[str(limit)] = r
                save(OUT / f"limit_{limit}.json", r)
                if r["status"] != "excluded":
                    break
    finally:
        save(
            OUT / "result.json",
            {"runs": rows, "wall_s": time.monotonic() - start, "cpu_s": timing() - cpu},
        )


if __name__ == "__main__":
    run()
