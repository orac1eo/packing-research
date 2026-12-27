"""Generate dyadic covers. Floating axes only propose exact overlap witnesses."""

from __future__ import annotations

import gzip
import json
import math
import time
from hashlib import sha256

import numpy as np
from proof43 import S, exact, witness
from sweep43 import RUNS, SOURCES, T, components, distances, groups, load, reflected, save, start

OUT = RUNS / "r43b_strict"
PAIRS = list(zip(T.i.tolist(), T.j.tolist(), strict=True))


def propose(a, b, depth):
    """Find interior points using intersections of inset circles and lines."""
    x, y, h = a
    u, v, t = b
    ca, sa = math.cos(h), math.sin(h)
    cb, sb = math.cos(t), math.sin(t)
    for margin in [depth * 0.15, depth * 0.06]:
        rad = 1 - margin
        hs = [(x, y, ca, sa), (u, v, cb, sb)]
        candidates = []
        dx, dy = u - x, v - y
        dist = math.hypot(dx, dy)
        if 0 < dist <= 2 * rad:
            scale = math.sqrt(max(0, rad * rad - dist * dist / 4)) / dist
            for z in (scale, -scale):
                candidates.append(((x + u) / 2 + z * dy, (y + v) / 2 - z * dx))
        for a0, b0, c, s in hs:
            candidates.append((a0 + 0.5 * c, b0 + 0.5 * s))
            for x0, y0, _, _ in hs:
                e = (a0 - x0) * c + (b0 - y0) * s + margin
                if abs(e) <= rad:
                    f = math.sqrt(max(0, rad * rad - e * e))
                    for k in (f, -f):
                        candidates.append((x0 + e * c - k * s, y0 + e * s + k * c))
        det = ca * sb - cb * sa
        if abs(det) > 1e-15:
            e = x * ca + y * sa + margin
            f = u * cb + v * sb + margin
            candidates.append(((sb * e - sa * f) / det, (ca * f - cb * e) / det))
        ok = [
            (i, j)
            for i, j in candidates
            if all(
                (i - X) ** 2 + (j - Y) ** 2 <= rad * rad + 3e-14
                and (i - X) * c + (j - Y) * s >= margin - 3e-14
                for X, Y, c, s in hs
            )
        ]
        if ok:
            yield (sum(i for i, _ in ok) / len(ok), sum(j for _, j in ok) / len(ok))
            return


def forest(z, bodies, r, chart, p, d):
    axis = math.atan((p + 0.5) / (1 << d)) + (math.pi / 2 if chart < 0 else 0)
    dist = distances(z, axis)
    other = reflected(z, axis).tolist()
    base = z.tolist()
    masks = [1 << i for i in range(15)]
    edges = []
    for k in np.argsort(dist):
        i, j = PAIRS[k]
        if dist[k] >= 0:
            break
        if masks[i] == masks[j]:
            continue
        for x, y in propose(other[i], base[j], float(-dist[k])):
            edge = [i, j, round(x * S), round(y * S)]
            if witness(bodies, edge, r, chart, p, d):
                edges.append(edge)
                m = masks[i] | masks[j]
                for h in range(15):
                    if m & (1 << h):
                        masks[h] = m
                break
        if len(edges) == 14:
            break
    return edges, components((i, j) for i, j, *_ in edges)


def cover(path, r, maxdepth, stop, deadline):
    z = load(path)
    bodies = exact(path)
    stack = [(chart, p, 0) for chart in (-1, 1) for p in (0, -1)]
    leaves = []
    cases = {}
    while stack:
        if time.process_time() > deadline:
            raise TimeoutError
        chart, p, d = stack.pop()
        edges, parts = forest(z, bodies, r, chart, p, d)
        if len(parts) > 1:
            if d < maxdepth and (d < stop or len(parts) > 2):
                stack.extend([(chart, 2 * p + 1, d + 1), (chart, 2 * p, d + 1)])
                continue
            tag = str(groups(parts))
            delta = math.pi / 2 if chart < 0 else 0
            lo = math.atan(p / (1 << d)) + delta
            hi = math.atan((p + 1) / (1 << d)) + delta
            rec = cases.setdefault(tag, {"intervals": 0, "lo": lo, "hi": hi, "width": 0.0})
            rec["intervals"] += 1
            rec["lo"] = min(rec["lo"], lo)
            rec["hi"] = max(rec["hi"], hi)
            rec["width"] += hi - lo
        leaves.append([chart, p, d, edges])
    return leaves, cases


def generate(out, files, r, stop, depth, budget):
    t, cpu = time.perf_counter(), time.process_time()
    start(
        out,
        budget,
        "The only unresolved strict cuts are the radial body and the known partial reflection."
        if not r
        else "Polygon-area necessary conflicts still restrict the possible reflected subsets.",
        "All-axis dyadic cover with rational interior disks",
        files.values(),
        radius=str(r),
        stop=stop,
        max_depth=depth,
    )
    result = {}
    for tag, path in files.items():
        try:
            leaves, cases = cover(path, r, depth, stop, cpu + budget - 1)
        except TimeoutError:
            result[tag] = {"status": "timeout"}
            break
        data = gzip.compress(json.dumps(leaves, separators=(",", ":")).encode(), mtime=0)
        (out / (tag + ".json.gz")).write_bytes(data)
        result[tag] = {
            "source": str(path),
            "leaves": len(leaves),
            "sha256": sha256(data).hexdigest(),
            "possible": cases,
        }
        print(tag, result[tag], time.process_time() - cpu, flush=True)
    result.update(cpu_s=time.process_time() - cpu, wall_s=time.perf_counter() - t)
    save(out / "result.json", result)


if __name__ == "__main__":
    generate(OUT, {k: v for k, v in SOURCES.items() if k in ("12", "36a", "36b")}, 0, 23, 30, 70)
