"""Replay every closed-axis cover and certify the strict near-neighbor graph."""

from __future__ import annotations

import gzip
import json
import sys
import time
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from pathlib import Path

from area43 import FILES, GRIDS
from area43 import OUT as AREA
from cover43 import OUT as STRICT
from proof43 import BALL, S, exact, positive, witness
from r12_certificate import norm_upper, verify
from sweep43 import RUNS, SOURCES, save, start

OUT = RUNS / "r43b_verify"
WITNESS = RUNS / "r36a_strict"
CONTROL = RUNS / "r36a_switch/certificate.json"
INITIAL = RUNS / "r12b2_strict/certificate_continuous.json"
STRICT_TAGS = ("12", "36a", "36b")
TRIPLE = {
    **{key: [3, 6, 8] for key in STRICT_TAGS},
    "35a": [1, 6, 8],
    **{key: [1, 8, 9] for key in ("35b", "40", "41")},
}
POINTS = {key: Path(f"experiments/r36/points_{key}.json") for key in "ab"}


def read(path):
    return json.loads(path.read_bytes())


def support(direction, n):
    u, v = direction
    a, b = n
    err = Q(8, S) * (abs(u) + abs(v))
    if a * u + b * v + err < 0:
        return abs(v * a - u * b) + err
    return norm_upper(direction)


def gap(p, q, axis):
    u, v = axis
    return (
        (q[0] - p[0]) * u + (q[1] - p[1]) * v - support(axis, p[2:]) - support((-u, -v), q[2:])
    ) / norm_upper(axis)


def rational(p):
    return [Q(v, S) for v in p]


def check_reference(key, bodies):
    """Certify edge distance < 2e-5, nonedge distance > 1.8e-4."""
    proof = read(WITNESS / f"certificate_{key}.json")
    assert verify(SOURCES["36" + key].read_bytes(), proof) >= 1996 and proof["center"] == ["0", "0"]
    inner = json.loads(POINTS[key].read_bytes(), parse_float=Q)
    edges = []
    for (i, j), axis in zip(combinations(range(15), 2), proof["axes"], strict=True):
        p, q = rational(bodies[i]), rational(bodies[j])
        if f"{i},{j}" in inner:
            pair = inner[f"{i},{j}"]
            for (x, y), (a, b, c, d) in zip(pair, (p, q), strict=True):
                dx, dy = x - a, y - b
                assert dx * dx + dy * dy < 1 and dx * c + dy * d > Q(8, S)
            (x, y), (a, b) = pair
            assert (x - a) ** 2 + (y - b) ** 2 < Q(2, 100000) ** 2
            edges.append((i, j))
        else:
            assert gap(p, q, axis) > Q(18, 100000)
    assert len(edges) == 30
    return set(edges)


def check_control(bodies):
    """Use the original rational line through center 6 without rounding the reflection."""
    original = read(INITIAL)
    assert verify(SOURCES["12"].read_bytes(), original) > 0
    assert original["center"] == ["0", "0"]
    a, b, *_ = bodies[6]
    c = Q(a * a - b * b, a * a + b * b)
    s = Q(2 * a * b, a * a + b * b)
    poses = []
    for i, p in enumerate(bodies):
        x, y, u, v = rational(p)
        if i not in TRIPLE["12"]:
            x, y, u, v = c * x + s * y, s * x - c * y, c * u + s * v, s * u - c * v
        poses.append((x, y, u, v))
    minimum = min(
        gap(poses[i], poses[j], axis)
        for (i, j), axis in zip(combinations(range(15), 2), read(CONTROL)["axes"], strict=True)
    )
    assert minimum > 0
    return int(minimum * 10**15)


def near(body, target, chart, p, d):
    """Bound each center and normal component error by 10^-5."""
    tol = S // 10**5 - 8
    if chart == 0:
        return all(abs(u - v) < tol for u, v in zip(body, target, strict=True))
    for i in (0, 2):
        x, y = body[i : i + 2]
        for a, b, z in [(x, y, target[i]), (-y, x, target[i + 1])]:
            for sign in (-1, 1):
                A, B = chart * sign * a, 2 * chart * sign * b
                bias = tol - sign * z
                if not positive(bias - A, B, bias + A, p, d):
                    return False
    return True


def groups(edges):
    seen = [{i} for i in range(15)]
    for i, j, *_ in edges:
        assert seen[i] != seen[j]
        union = seen[i] | seen[j]
        for k in union:
            seen[k] = union
    return sorted([sorted(group) for i, group in enumerate(seen) if i == min(group)], key=len)


def replay(out, key, path, r, bodies, refs):
    blob = (out / (key + ".json.gz")).read_bytes()
    rec = read(out / "result.json")[key]
    assert sha256(blob).hexdigest() == rec["sha256"]
    assert rec["source"] == str(path)
    leaves = json.loads(gzip.decompress(blob))
    intervals = {-1: [], 1: []}
    count = 0
    possibilities = []
    for chart, p, d, edges in leaves:
        assert chart in (-1, 1) and 0 <= d <= 60
        intervals[chart].append((Q(p, 1 << d), Q(p + 1, 1 << d)))
        for edge in edges:
            assert all(type(v) is int for v in edge)
            assert witness(bodies, edge, r, chart, p, d)
            count += 1
        parts = groups(edges)
        assert len(parts) <= 2
        if len(parts) == 1:
            continue
        cut = parts[0]
        assert cut in (TRIPLE[key], TRIPLE[key][:1])
        if r == 0:
            target = "b" if (len(cut) == 3) ^ (key == "36b") else "a"
            for i, (body, ref) in enumerate(zip(bodies, refs[target], strict=True)):
                moved = (i in cut) ^ (len(cut) == 3)
                assert near(body, ref, chart if moved else 0, p, d), (key, cut, i, body, ref)
        possibilities.append([chart, p, d, cut])
    for seq in intervals.values():
        at = -1
        for lo, hi in sorted(seq):
            assert lo == at < hi
            at = hi
        assert at == 1
    return {"intervals": len(leaves), "edges": count, "remaining": possibilities}


def verify_all():
    bodies = {k: exact(v) for k, v in FILES.items()}
    for k, path in GRIDS.items():
        data = read(FILES[k])
        assert data["placements"] == [[r[v] for v in ("x", "y", "theta")] for r in read(path)]
    refs = {k: bodies["36" + k] for k in "ab"}
    graphs = {k: check_reference(k, v) for k, v in refs.items()}
    assert graphs["a"] ^ graphs["b"] == {(3, 13), (3, 9)}
    for k in ("12", "36a", "36b"):
        assert all(
            near(x, y, 0, 0, 0)
            for x, y in zip(bodies[k], refs["b" if k == "36b" else "a"], strict=True)
        )
    result = {"switch_gap_1e-15": check_control(bodies["12"])}
    for key, folder, tags, r in [
        ("strict", STRICT, STRICT_TAGS, 0),
        ("polygon", AREA, FILES, BALL),
    ]:
        result[key] = {k: replay(folder, k, FILES[k], r, bodies[k], refs) for k in tags}
    return result


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    t, cpu = time.perf_counter(), time.process_time()
    record = "--record" in sys.argv
    if record:
        files = [INITIAL, CONTROL, *FILES.values(), *GRIDS.values(), *POINTS.values()]
        for folder in (STRICT, AREA):
            files.extend([folder / "result.json", *folder.glob("*.json.gz")])
        start(
            OUT,
            45,
            "The entire strict near-neighbor switch family has just two graphs.",
            "Exact dyadic coverage and graph stability via support and inner-point bounds",
            files,
        )
    result = verify_all()
    result.update(cpu_s=time.process_time() - cpu, wall_s=time.perf_counter() - t)
    if record:
        save(OUT / "result.json", result)
    print(result["switch_gap_1e-15"], result["cpu_s"])


if __name__ == "__main__":
    main()
