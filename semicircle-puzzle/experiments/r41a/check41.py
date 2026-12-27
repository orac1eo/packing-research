"""Check the archived split certificates using unbounded Python integer arithmetic."""

import gzip
import json
import struct
import sys
import time
from hashlib import sha256

import tilt34
from box import LEADER, poses
from branch41 import NEW, OLD, ROOT, SLOPES, begin, model, save, timing


def validate(tape, matrix, rhs, widths):
    """Every internal node splits an integer interval into two nonempty parts."""
    index = nodes = leaves = 0
    n = len(widths)
    size = struct.Struct(f"<{len(rhs)}i")
    entries = [[(j, c) for j, c in enumerate(row) if c] for row in matrix]

    def visit(lo, hi):
        nonlocal index, nodes, leaves
        op = tape[index]
        index += 1
        nodes += 1
        if op == 255:
            weights = size.unpack_from(tape, index)
            index += size.size
            assert min(weights) >= 0
            coeff = [0] * n
            cap = 0
            for r, w in enumerate(weights):
                if w:
                    cap += w * rhs[r]
                    for j, c in entries[r]:
                        coeff[j] += w * c
            assert sum(c * (lo[j] if c >= 0 else hi[j]) for j, c in enumerate(coeff)) > cap
            leaves += 1
        elif op == 254:
            assert lo == hi and any(
                sum(c * lo[j] for j, c in row) > b for row, b in zip(entries, rhs, strict=True)
            )
            leaves += 1
        else:
            pivot = tape[index] - max(7, widths[op])
            index += 1
            assert op < n and lo[op] <= pivot < hi[op]
            high = hi.copy()
            high[op] = pivot
            visit(lo, high)
            low = lo.copy()
            low[op] = pivot + 1
            visit(low, hi)

    visit([-x for x in widths], list(widths))
    assert index == len(tape) and nodes == 2 * leaves - 1
    return nodes


def recheck(folder):
    start, cpu = time.perf_counter(), timing()
    source = ROOT / folder
    a, b, k = model(LEADER, verify=True)
    p = poses(OLD)
    q = poses(NEW)
    shifts = [(x - v, y - w, t - u) for (x, y, t), (v, w, u) in zip(q, p, strict=True)]
    assert {s[:2] for s in shifts} == {(-18, 71)}
    assert [s[2] for s in shifts] == [-int(i in (3, 7)) for i in range(15)]
    for i, j, g, rhs, minimal, _ in json.loads(SLOPES.read_bytes())["cases"]["0"]:
        assert (i, j) == (0, 3)
        assert tilt34.check(p[i], p[j], g, rhs) == minimal > 2 * 10**46
    results = []
    for path in sorted(source.glob("*.bin.gz")):
        meta = json.loads(path.with_suffix("").with_suffix(".json").read_bytes())
        assert meta["status"] == "excluded"
        data = path.read_bytes()
        assert sha256(data).hexdigest() == meta["sha256"]
        label = meta["label"]
        if label.startswith("absolute"):
            width = int(label[len("absolute") :])
            assert 4 <= width <= 7 and meta["width"] == width
            widths = [(2 if i % 3 != 2 else 1) * width if bound else 0 for i, bound in enumerate(k)]
        else:
            widths = meta["widths"]
            expected = k.tolist()
            if label == "anchored7":
                for i in (5, 6, 7, 33, 34):
                    expected[i] = 0
            else:
                assert label in ("relative5", "relative6", "relative7")
                expected = [min(v, int(label[-1])) for v in expected]
            assert widths == expected
        n = validate(gzip.decompress(data), a.tolist(), b.tolist(), widths)
        assert n == meta["nodes"]
        results.append({"label": meta["label"], "nodes": n, "widths": widths})
        print(meta["label"], n, flush=True)
    assert results
    return {"checked": results, "cpu_s": timing() - cpu, "wall_s": time.perf_counter() - start}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    if len(sys.argv) == 3:
        out = ROOT / sys.argv[2]
        begin(
            out,
            45,
            "Independent Python integer replay",
            "Every accepted certificate checks by exact integer summation.",
            folder_name=sys.argv[1],
        )
        save(out / "result.json", recheck(sys.argv[1]))
    else:
        print(recheck(sys.argv[1]))
