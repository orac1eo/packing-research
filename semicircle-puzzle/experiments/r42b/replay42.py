"""Check geometry and integer tree coverage without LP solves."""

import gzip
import json
import sys
import time
from hashlib import sha256

from check41 import validate
from local42 import CUTS, DEST, LEADER, REJECTED, RUNS, SLOPE_CODE, K, begin, save, system

EXTRA = DEST / "extra.json"
OUT = RUNS / "r42b_verify"


def read(path):
    return json.loads(path.read_bytes())


def replay(folder=DEST):
    assert (
        sha256(REJECTED.read_bytes()).hexdigest()
        == "e6fbeda747245e4d09a134321509ce550d390263515def43248128aa4c8a7e69"
    )
    cert, extra = read(CUTS), read(EXTRA)
    assert len(cert["contacts"]) == 30 and len(extra) == 24
    target = read(folder / "manifest.json")["target"]
    assert target == LEADER
    a, b, k = system(cert, extra, verify=True, bound=target)
    assert a.shape == (109, 45)
    assert (a[:, 26] != 0).any()
    assert (k.reshape((15, 3))[:, 2] == K).all()
    assert sorted(map(tuple, [(c[0], c[1]) for c in cert["contacts"] if c[3] < 0])) == [
        (4, 10),
        (9, 14),
        (12, 14),
    ]
    results = []
    for r in read(folder / "result.json")["cases"]:
        if r["status"] != "excluded":
            continue
        label = r["label"]
        assert label in ("relative7", "relative4", "relative2")
        assert k.clip(max=int(label[-1])).tolist() == r["widths"]
        data = (folder / (label + ".bin.gz")).read_bytes()
        assert sha256(data).hexdigest() == r["sha256"]
        n = validate(gzip.decompress(data), a.tolist(), b.tolist(), r["widths"])
        assert n == r["nodes"]
        results.append({"label": label, "nodes": n})
    assert results
    return results


def main():
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    save_record = len(sys.argv) == 2 and sys.argv[1] == "--record"
    start, cpu = time.perf_counter(), time.process_time()
    if save_record:
        begin(
            OUT,
            35,
            "Exact geometric replay and Python integer validation",
            "All proof leaves survive independent replay.",
            CUTS,
            EXTRA,
            SLOPE_CODE,
            DEST / "result.json",
            *DEST.glob("*.bin.gz"),
        )
    checked = replay()
    result = {
        "checked": checked,
        "cpu_s": time.process_time() - cpu,
        "wall_s": time.perf_counter() - start,
    }
    if save_record:
        save(OUT / "result.json", result)
    print(result)


if __name__ == "__main__":
    main()
