"""Check both robust certificate families without a search."""

from __future__ import annotations

import sys
import time

from area43 import FILES
from proof43 import BALL, S, exact
from refine43 import OUT as REFINED
from robust43 import CENTERS
from robust43 import OUT as COARSE
from sweep43 import RUNS, save, start
from verify43 import read, replay

OUT = RUNS / "r43b_replay"


def check():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    t, cpu = time.perf_counter(), time.process_time()
    record = "--record" in sys.argv
    if record:
        paths = [FILES[key] for key in CENTERS]
        for folder in (COARSE, REFINED):
            paths.extend([folder / "result.json", *folder.glob("*.json.gz")])
        start(
            OUT,
            30,
            "All four pose neighborhoods retain only the singleton and the known triple at width 0.025.",
            "Exact arithmetic replay of every dyadic cover, interval forest and common disk",
            paths,
        )
    result = {}
    for key in CENTERS:
        body = exact(FILES[key])
        result[key] = {}
        for folder in (COARSE, REFINED):
            m = read(folder / "result.json")[key]["milli"]
            assert 1 <= m <= 25 and (folder != REFINED or m == 25)
            r = replay(folder, key, FILES[key], BALL + S * m // 1000, body, None)
            result[key][folder.name] = {
                "milli": m,
                "intervals": r["intervals"],
                "edges": r["edges"],
            }
        print(key, result[key], flush=True)
    result.update(cpu_s=time.process_time() - cpu, wall_s=time.perf_counter() - t)
    if record:
        save(OUT / "result.json", result)


if __name__ == "__main__":
    check()
