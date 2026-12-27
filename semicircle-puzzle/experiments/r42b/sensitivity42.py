"""Measure which of the violated contact cuts obstruct local repairs."""

import itertools
import subprocess
import tempfile
import time
from hashlib import sha256

import numpy as np
from bounds26 import encode
from domains42 import (
    CODE,
    CUTS,
    EXTRA,
    PROJECTIONS,
    RUN34,
    RUNS,
    SLOPE_CODE,
    begin,
    build,
    dual_rows,
    read,
    save,
    system,
    timing,
)

OUT = RUNS / "r42b_sensitivity"


def run(exe, a, b, k, width, angles, cap):
    a, b = dual_rows(a, b, k)
    k = k.copy()
    k.reshape((15, 3))[:, :2] = k.reshape((15, 3))[:, :2].clip(max=width)
    k[2::3] = angles
    data = encode(a, b, k).encode()
    result = {
        "positions": width,
        "angles": angles,
        "sha256": sha256(data).hexdigest(),
        "rows": len(b),
    }
    try:
        raw = subprocess.check_output([exe], input=data, timeout=cap)
    except subprocess.TimeoutExpired:
        return result | {"status": "timeout"}
    nodes, ok, *v = map(int, raw.split())
    if ok:
        assert len(v) == 45 and np.all(np.abs(v) <= k) and np.all(a @ v <= b)
        result["witness"] = v
    return result | {"nodes": nodes, "status": "admitted" if ok else "excluded"}


def main():
    start, cpu = time.perf_counter(), timing()
    begin(
        OUT,
        66,
        "Rebuild all dual bounds after dropping chosen offending edges, then expand the angle window.",
        "Some individual rejected contacts obstruct a relative width-three repair even without the other offending edges.",
        CUTS,
        EXTRA,
        SLOPE_CODE,
        CODE,
        RUN34,
        PROJECTIONS,
    )
    cert = read(CUTS)
    a, b, k = system(cert, read(EXTRA))
    bad = {tuple(c[:2]): i + 55 for i, c in enumerate(cert["contacts"]) if c[3] < 0}
    assert len(bad) == 3 and sorted(np.nonzero(b < 0)[0]) == sorted(bad.values())
    k.reshape((15, 3))[:, :2] *= 2
    results = []
    with tempfile.TemporaryDirectory() as tmp:
        exe = build(tmp)
        plan = [(edges, 3, 3, 5) for n in (3, 2, 1) for edges in itertools.combinations(bad, n)]
        plan.extend([((), 3, 7, 15), ((), 2, 7, 10)])
        for dropped, width, angles, limit in plan:
            limit = min(limit, 62 + cpu - timing())
            if limit < 1:
                break
            keep = np.ones(len(b), bool)
            for p in dropped:
                keep[bad[p]] = False
            r = run(exe, a[keep], b[keep], k, width, angles, limit)
            r.update(dropped=dropped, cumulative_cpu=timing() - cpu)
            if r["status"] == "admitted":
                r["failed_rows"] = np.flatnonzero(a @ r["witness"] > b).tolist()
            results.append(r)
            print(r, flush=True)
    save(
        OUT / "result.json",
        {"cases": results, "cpu_s": timing() - cpu, "wall_s": time.perf_counter() - start},
    )


if __name__ == "__main__":
    main()
