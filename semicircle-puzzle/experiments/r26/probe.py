"""Test exact projection on nested displacement boxes."""

import subprocess
import tempfile
import time

from bounds26 import dual_rows, encode, system
from trial import build, timing

start, cpu = time.monotonic(), timing()
with tempfile.TemporaryDirectory() as tmp:
    exe = build(tmp)
    a, b, k = system(0)
    a, b = dual_rows(a, b, k)
    print(len(a), flush=True)
    for w in (7, 8, 14):
        bounds = k.clip(max=w)
        data = encode(a, b, bounds)
        t = time.monotonic()
        try:
            print(w, subprocess.check_output([exe], text=True, input=data, timeout=20), flush=True)
        except subprocess.TimeoutExpired:
            print(w, "limited", flush=True)
        print(time.monotonic() - t, flush=True)
print(time.monotonic() - start, timing() - cpu)
