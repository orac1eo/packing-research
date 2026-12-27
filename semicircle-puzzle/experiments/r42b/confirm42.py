"""Confirm the obstructing cuts and replay the enlarged angular search."""

import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np
from bounds26 import encode
from domains42 import (
    CUTS,
    EXTRA,
    PROJECTIONS,
    RUNS,
    SLOPE_CODE,
    begin,
    dual_rows,
    read,
    save,
    system,
    timing,
)
from sensitivity42 import OUT as ORIGINAL

OUT = RUNS / "r42b_confirm"
SPARSE = Path("experiments/r34/sparse.cpp")


def main():
    start, cpu = time.perf_counter(), timing()
    archive = ORIGINAL / "result.json"
    begin(
        OUT,
        40,
        "Reversible pose enumeration and single-failure witness checks",
        "The obstruction persists with pair 9–14 removed, while each other deletion admits an integer relaxation witness.",
        CUTS,
        EXTRA,
        SLOPE_CODE,
        PROJECTIONS,
        SPARSE,
        archive,
    )
    cert = read(CUTS)
    a, b, k = system(cert, read(EXTRA))
    k.reshape((15, 3))[:, :2] *= 2
    data = read(archive)["cases"]
    witnesses = {}
    for case in data:
        if len(case.get("failed_rows", [])) != 1:
            continue
        idx = case["failed_rows"][0]
        pair = cert["contacts"][idx - 55][:2]
        v = np.asarray(case["witness"])
        assert (abs(v) <= k.clip(max=3)).all()
        assert np.flatnonzero(a @ v > b).tolist() == [idx]
        witnesses[str(pair)] = {"failed": pair, "witness": v.tolist()}
    assert sorted(witnesses) == ["[12, 14]", "[4, 10]"]
    records = []
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "sparse"
        subprocess.run(["c++", "-std=c++17", "-O3", "-march=native", SPARSE, "-o", exe], check=True)
        for case in data:
            if case["status"] != "excluded" or case["positions"] != 3:
                continue
            keep = np.ones(len(a), bool)
            for i, c in enumerate(cert["contacts"]):
                if c[:2] in case["dropped"]:
                    keep[i + 55] = False
            x, y = dual_rows(a[keep], b[keep], k)
            caps = k.clip(max=3)
            caps[2::3] = case["angles"]
            payload = encode(x, y, caps).encode()
            r = {"dropped": case["dropped"], "angles": case["angles"]}
            try:
                raw = subprocess.check_output(
                    [exe, "0"], input=payload, timeout=max(1, min(16, 36 + cpu - timing()))
                )
                n, admitted, *_ = map(int, raw.split())
                assert not admitted
                r.update(status="excluded", nodes=n)
            except subprocess.TimeoutExpired:
                r["status"] = "timeout"
            records.append(r)
            print(r, flush=True)
    save(
        OUT / "result.json",
        {
            "cases": records,
            "controls": list(witnesses.values()),
            "wall_s": time.perf_counter() - start,
            "cpu_s": timing() - cpu,
        },
    )


if __name__ == "__main__":
    main()
