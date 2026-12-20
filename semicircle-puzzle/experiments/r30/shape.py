"""Inspect the scale of the projected integer coordinates."""

import time

import numpy as np
from conflicts import TARGET
from extend import BANK, Extension
from rank23 import prices

t, cpu = time.monotonic(), time.process_time()
g = Extension((450, 110), 500, 0.0077, 900)
pool = np.load(BANK)
for idx in (0, 100, 36445, 125000):
    p = pool[idx]
    base, steps, T, z, G, room = g.setup(p, TARGET, 3, 750)
    print(
        idx,
        prices(g, pool[idx : idx + 1]),
        np.round(np.diag(T)[:31], 4),
        np.max(abs(g.transform)),
        np.log(abs(np.diag(T)[:31])).mean(),
    )
print(time.monotonic() - t, time.process_time() - cpu)
