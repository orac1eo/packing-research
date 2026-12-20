"""Replay the box tests with an independent reversible-domain enumerator."""

import argparse
import subprocess
import tempfile
import time
from pathlib import Path

from run34 import CONTROL, FRAMES, SLOPES, digest, now_utc, prepare, save, solve, timing

SPARSE = Path("experiments/r34/sparse.cpp")


def main(out):
    out.mkdir()
    t, cpu = time.monotonic(), timing()
    files = [SPARSE, SLOPES, Path("experiments/r34/replay.py"), Path("experiments/r34/run34.py")]
    save(
        out / "manifest.json",
        {
            "created_utc": now_utc(),
            "seed": "deterministic",
            "budget_cpu_s": 200,
            "threads": 1,
            "method": "Reversible pose sets",
            "hypothesis": "A second traversal reproduces the exclusions and can resolve timed-out boxes",
            "inputs": {str(f): digest(f) for f in files},
        },
    )
    records = {}
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "sparse"
        subprocess.run(["c++", "-std=c++17", "-O3", "-march=native", SPARSE, "-o", exe], check=True)
        models = {f: prepare(f) for f in FRAMES}

        def test(frame, model, k, absolute, limit):
            left = 196 - (timing() - cpu)
            if left <= 1:
                return
            key = f"{frame}_{k}_{int(absolute)}"
            r = solve(exe, model, k, absolute, min(left, limit))
            records[key] = r
            save(out / f"{key}.json", r)
            print(key, r["status"], r.get("nodes"), r["cpu_s"], flush=True)

        test(-1, prepare(0, CONTROL), 4, False, 8)
        test(0, models[0], 4, False, 10)
        for f in [345, 0, 172, 229]:
            test(f, models[f], 4, True, 31)
        for k in (5, 6, 7):
            for f in [345, 0, 172, 229]:
                test(f, models[f], k, False, 16)
    save(
        out / "result.json",
        {"cases": records, "cpu_s": timing() - cpu, "wall_s": time.monotonic() - t},
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    main(parser.parse_args().out)
