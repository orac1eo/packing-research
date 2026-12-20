"""Compile the existing deterministic solver with larger bitsets for relative shifts."""

import subprocess
import tempfile
import time
from pathlib import Path

from bounds26 import encode, system
from proof import ROOT, timing


def build(tmp):
    src = (ROOT / "branch.cpp").read_text()
    src = (
        src.replace("256", "768")
        .replace("W=64", "W=200")
        .replace("k>3", "k>4")
        .replace("max({x,y,t})>7", "max(x,y)>14 || t>7")
    )
    target = Path(tmp) / "relative"
    subprocess.run(
        ["c++", "-O3", "-march=native", "-x", "c++", "-", "-o", target],
        input=src,
        text=True,
        check=True,
    )
    return target


if __name__ == "__main__":
    start, cpu = time.monotonic(), timing()
    with tempfile.TemporaryDirectory() as tmp:
        exe = build(tmp)
        a, b, k = system(0)
        for w in (4, 5, 7):
            bounds = k.copy()
            bounds[bounds == 14] = 2 * w
            bounds[bounds == 7] = w
            data = encode(a, b, bounds)
            t = time.monotonic()
            try:
                print(
                    w, subprocess.check_output([exe], text=True, input=data, timeout=8), flush=True
                )
            except subprocess.TimeoutExpired:
                print(w, "limited", flush=True)
            print(time.monotonic() - t, flush=True)
    print(time.monotonic() - start, timing() - cpu)
