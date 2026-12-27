"""Strengthen the obstruction to allow movement of every reflected or fixed pose."""

from __future__ import annotations

import gzip
import json
import time
from hashlib import sha256

from area43 import FILES
from cover43 import cover
from proof43 import BALL, S
from sweep43 import RUNS, save, start
from verify43 import TRIPLE, groups

OUT = RUNS / "r43b_robust"
CENTERS = ("40", "41", "35a", "35b")
LEVELS = (20, 10, 5, 2, 1)


def main():
    t, cpu = time.perf_counter(), time.process_time()
    start(
        OUT,
        85,
        "Up to twenty thousand grid units of total pose perturbation still cannot create a new reflected subset.",
        "Stronger common disks and dyadic interval subdivision",
        [FILES[k] for k in CENTERS],
        levels_milli=LEVELS,
    )
    result = {}
    for key in CENTERS:
        attempts = []
        for level in LEVELS:
            r = BALL + level * S // 1000
            try:
                leaves, _ = cover(FILES[key], r, 7, 6, cpu + 83)
            except TimeoutError:
                attempts.append({"level": level, "status": "timeout"})
                break
            bad = 0
            for _, _, _, edges in leaves:
                parts = groups(edges)
                if len(parts) > 2 or (
                    len(parts) == 2 and parts[0] not in (TRIPLE[key], TRIPLE[key][:1])
                ):
                    bad += 1
            attempts.append({"level": level, "unresolved": bad, "intervals": len(leaves)})
            if not bad:
                data = gzip.compress(json.dumps(leaves, separators=(",", ":")).encode(), mtime=0)
                (OUT / (key + ".json.gz")).write_bytes(data)
                result[key] = {
                    "source": str(FILES[key]),
                    "sha256": sha256(data).hexdigest(),
                    "attempts": attempts,
                    "milli": level,
                }
                break
        else:
            result[key] = {"attempts": attempts}
        print(key, attempts, time.process_time() - cpu, flush=True)
    result.update(cpu_s=time.process_time() - cpu, wall_s=time.perf_counter() - t)
    save(OUT / "result.json", result)


if __name__ == "__main__":
    main()
