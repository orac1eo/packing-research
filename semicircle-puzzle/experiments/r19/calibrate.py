"""Use the old winner as a positive control before the pilots."""

import json
import time

from pilot import BASE, score_file
from search import POOL
from slices import Slices, np

g = Slices(420, 0.008, 850)
pool = np.load(POOL)
p = np.array([list(row.values()) for row in json.loads(BASE.read_bytes())])
t = (score_file(BASE).score - g.model.state.radius) * 1e6 + 0.0004
for radius in (0.072, 0.081, 0.09):
    start = time.perf_counter()
    rows = 0
    recovered = False
    for j in [37611, *range(50)]:
        for i, n, size, y in g.candidates(pool[j], t, radius, 90000, 3):
            rows += n
            if j == 37611 and len(y):
                recovered |= bool(np.any(np.max(abs(y - p), axis=(1, 2)) < 1e-10))
    print(radius, recovered, rows, time.perf_counter() - start, flush=True)
