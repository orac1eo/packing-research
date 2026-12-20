"""Repeat the relative-five result using the earlier independent prefix tables."""

import argparse
import subprocess
import tempfile
import time
from hashlib import sha256
from pathlib import Path

from run34 import ROOT, SLOPES, digest, encode, now_utc, prepare, save, timing

SOURCE = Path("experiments/r17c/recheck.cpp")


def main(out):
    out.mkdir()
    t, cpu = time.monotonic(), timing()
    files = [
        SOURCE,
        SLOPES,
        Path("experiments/r34/control.py"),
        Path("experiments/r34/run34.py"),
        ROOT / "r26a_345/cuts.json",
    ]
    save(
        out / "manifest.json",
        {
            "created_utc": now_utc(),
            "seed": "deterministic",
            "budget_cpu_s": 77,
            "threads": 1,
            "method": "Independent prefix masks",
            "hypothesis": "The relative five result survives an independent search",
            "inputs": {str(p): digest(p) for p in files},
        },
    )
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "prefix"
        cpp = (
            SOURCE.read_text()
            .replace("bitset<729>", "bitset<1331>")
            .replace("{a,b,c}) > 4", "{a,b,c}) > 5")
        )
        subprocess.run(
            ["c++", "-std=c++17", "-O3", "-march=native", "-x", "c++", "-", "-o", exe],
            input=cpp,
            text=True,
            check=True,
        )
        a, b, k = prepare(345)
        data = encode(a, b, k.clip(max=5))
        result = {"sha256": sha256(data.encode()).hexdigest()}
        try:
            line = subprocess.check_output(
                [exe], input=data, text=True, timeout=max(1, 75 - (timing() - cpu))
            )
            nodes, ok = map(int, line.split())
            result.update(nodes=nodes, status="admitted" if ok else "excluded")
        except subprocess.TimeoutExpired:
            result["status"] = "limited"
    result.update(cpu_s=timing() - cpu, wall_s=time.monotonic() - t)
    save(out / "result.json", result)
    print(result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    main(parser.parse_args().out)
