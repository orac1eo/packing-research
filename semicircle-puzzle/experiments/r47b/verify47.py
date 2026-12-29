"""Verify the raw survey, polygon replay and pilot record against input digests."""

import hashlib
import json
from pathlib import Path

import numpy as np

RUNS = Path("experiments/runs")


def verify(path, digest):
    if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Hash mismatch on {path}")


def main():
    results = {}
    for name in ("controls", "sweep", "check", "cross", "pilot"):
        folder = RUNS / f"r47b_{name}"
        spec = json.loads((folder / "manifest.json").read_text())
        for path, digest in spec["inputs"].items():
            verify(Path(path), digest)
        result = json.loads((folder / "result.json").read_text())
        assert result["cpu_s"] <= spec["budget_cpu_s"]
        print(name, result["cpu_s"], result["wall_s"])
        results[name] = result
    print(
        "Total CPU and elapsed", *[sum(a[k] for a in results.values()) for k in ("cpu_s", "wall_s")]
    )
    verify(RUNS / "r47b_check/rescued.npy", results["check"]["sha256"])
    seen = {}
    for item in results["sweep"]["records"]:
        path = RUNS / "r47b_sweep" / f"{item['name']}{item['branch']}.npy"
        verify(path, item["sample_sha256"])
        assert item["checked"] == item["source_rows"]
        record = next(row for row in results["check"]["records"] if row["source"] == path.name)
        assert item["beyond"] == len(record["cases"])
        table = np.load(path)
        for r in record["cases"]:
            x = table[table[:, 0] == r["source_index"]][0]
            assert np.array_equal(x[1:11], r["key"])
            args = (int(x[17]), r["offsets"])
            key = tuple(r["key"])
            assert seen.setdefault(key, args) == args
            if r["new"]:
                assert min(abs(a) for a in r["passes"]) > 3
            else:
                assert not r["passes"]
        print(path.name, len(record["cases"]), record["beyond"])
    assert len(seen) >= 2
    for item in results["cross"]["records"]:
        assert all(max(c["areas"]) < 1 for c in item["checks"])
        for cuts in item["crosses"]:
            assert all(max(c["areas"][0]) < 1 for c in cuts)
    pilot = results["pilot"]["trials"]
    assert len(pilot) == 48 and all(not x["capped"] and x["leaves"] == 0 for x in pilot)
    print("Nodes", sum(x["nodes"] for x in pilot))


if __name__ == "__main__":
    main()
