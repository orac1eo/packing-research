"""Subdivide only intervals still admitting an unrecognized cut."""

from __future__ import annotations

import gzip
import json
import math
import time
from hashlib import sha256

from area43 import FILES
from cover43 import forest, propose
from proof43 import BALL, S, exact, witness
from robust43 import CENTERS
from robust43 import OUT as COARSE
from sweep43 import RUNS, load, reflected, save, start
from verify43 import TRIPLE, groups, read

OUT = RUNS / "r43b_refine"
LEVELS = (25, 20, 15, 12, 10, 8, 5, 3)


def strengthened(key, z, bodies, r, deadline):
    stack = [(s, p, 0) for s in (-1, 1) for p in (0, -1)]
    leaves = []
    allowed = (TRIPLE[key], TRIPLE[key][:1])
    while stack:
        assert time.process_time() < deadline
        s, p, d = stack.pop()
        edges, _ = forest(z, bodies, r, s, p, d)
        parts = groups(edges)
        if len(parts) > 2 or (len(parts) == 2 and parts[0] not in allowed):
            if d >= 7:
                axis = math.atan((p + 0.5) / (1 << d)) + (math.pi / 2 if s < 0 else 0)
                other = reflected(z, axis).tolist()
                base = z.tolist()
                while len(parts) > 2 or (len(parts) == 2 and parts[0] not in allowed):
                    merged = False
                    for a in parts[0]:
                        for b in (v for g in parts[1:] for v in g):
                            i, j = sorted((a, b))
                            margin = r / S + 0.5 / (1 << d)
                            for x, y in propose(other[i], base[j], margin / 0.15):
                                edge = [i, j, round(x * S), round(y * S)]
                                if witness(bodies, edge, r, s, p, d):
                                    edges.append(edge)
                                    parts = groups(edges)
                                    merged = True
                                    break
                            if merged:
                                break
                        if merged:
                            break
                    if not merged:
                        break
            if len(parts) > 2 or (len(parts) == 2 and parts[0] not in allowed):
                if d >= 14:
                    return None, [s, p, d, parts]
                stack.extend([(s, 2 * p + 1, d + 1), (s, 2 * p, d + 1)])
                continue
        leaves.append([s, p, d, edges])
    return leaves, None


def main():
    t, cpu = time.perf_counter(), time.process_time()
    start(
        OUT,
        90,
        "Subdivide unresolved cuts past the coarse depth and improve robustness on both charts.",
        "Adaptive dyadic refinement with inset bias",
        [COARSE / "result.json", *[FILES[k] for k in CENTERS]],
        levels_milli=LEVELS,
    )
    result = {}
    for key in CENTERS:
        z = load(FILES[key])
        bodies = exact(FILES[key])
        attempts = []
        for level in LEVELS:
            if level < read(COARSE / "result.json")[key]["milli"]:
                break
            leaves, unresolved = strengthened(key, z, bodies, BALL + level * S // 1000, cpu + 87)
            attempts.append({"level": level, "unresolved_example": unresolved})
            if leaves:
                data = gzip.compress(json.dumps(leaves, separators=(",", ":")).encode(), mtime=0)
                (OUT / (key + ".json.gz")).write_bytes(data)
                result[key] = {
                    "source": str(FILES[key]),
                    "sha256": sha256(data).hexdigest(),
                    "attempts": attempts,
                    "milli": level,
                }
                break
        print(key, attempts, time.process_time() - cpu, flush=True)
    result.update(cpu_s=time.process_time() - cpu, wall_s=time.perf_counter() - t)
    save(OUT / "result.json", result)


if __name__ == "__main__":
    main()
