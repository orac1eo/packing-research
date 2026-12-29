"""Recheck support files, control memberships and order of pilot visits."""

import hashlib
import json
from pathlib import Path

import numpy as np
from pilot41 import input_bank
from pilot49 import batches

ROOT = Path("experiments/runs")


def verify(path, digest):
    if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Changed file {path}")


def geometry(data, bank):
    """Rebuild the seven wall witnesses from the serialized integers alone."""
    error = 0.0
    for first in range(0, len(data), 2048):
        part = data[first : first + 2048]
        keys = bank[part[:, 0].astype(int)]
        t = keys[:, 0] / 1e6
        endpoint = np.column_stack((-np.sin(t), np.cos(t))) * 1e6
        wall = np.stack(
            [
                endpoint,
                -endpoint,
                keys[:, 1:3],
                keys[:, 3:5],
                keys[:, 5:7],
                part[:, 5:7],
                part[:, 7:9],
            ],
            axis=1,
        )
        v = wall - part[:, None, 10:12]
        dist = np.linalg.norm(v, axis=2)
        dist[:, 2:] += 1e6
        gap = dist - part[:, 9:10]
        assert gap.max() < 2e-7
        idx = np.searchsorted([0, 1, 3, 8, 9], part[:, 2])
        error = max(
            error, float(abs(gap[:, -2:]).max()), float(abs(gap[np.arange(len(gap)), idx]).max())
        )
        tri = np.stack([v[np.arange(len(v)), idx], v[:, 5], v[:, 6]], axis=1)
        following = np.roll(tri, -1, axis=1)
        cross = tri[:, :, 0] * following[:, :, 1] - tri[:, :, 1] * following[:, :, 0]
        assert np.all(cross * cross[:, :1] > 0)
    assert error < 2e-7
    return error


def main():
    outputs = {}
    for name in ("supports", "control", "pilot"):
        run = ROOT / f"r49c_{name}"
        spec = json.loads((run / "manifest.json").read_text())
        result = json.loads((run / "result.json").read_text())
        for field in ("method", "hypothesis", "budget_cpu_s", "budget_wall_s"):
            assert result[field] == spec[field]
        for field in ("cpu_s", "wall_s"):
            assert 0 < result[field] <= result["budget_" + field]
        for path, digest in spec["sources"].items():
            verify(Path(path), digest)
        outputs[name] = result
        print(name, result["cpu_s"], result["wall_s"])
    controls = outputs["control"]["records"]
    for w in (0.071, 0.085):
        rows = [x for x in controls if x["window"] == w]
        assert len(rows) == 7
        print(
            w,
            [
                (
                    sum(x[t + "_recovery"] for x in rows),
                    sum(x[t + "_counts"][0] for x in rows),
                    sum(x[t + "_counts"][1] >= 512 for x in rows),
                )
                for t in ["old", "new"]
            ],
        )
        print("Largest required window", max(x["required_at_offset15"] for x in rows))
    pilot = outputs["pilot"]
    path = ROOT / "r49c_pilot/visited.npy"
    verify(path, pilot["sha256"])
    v = np.load(path)
    assert len(v) == pilot["tasks"]
    assert sum(v[:, 2]) == pilot["nodes"] and sum(v[:, 3]) == pilot["leaves"]
    assert np.bincount(v[:, 0], minlength=2).tolist() == pilot["by_branch"]
    for r in outputs["supports"]["records"]:
        k = r["branch"]
        path = ROOT / f"r49c_supports/tasks{k}.npy"
        verify(path, r["sha256"])
        data = np.load(path)
        assert len(data) == r["saved"] and (np.diff(data[:, 12]) <= 0).all()
        assert data[:, 9].max() <= 2.9485269238856113e6
        assert np.all(data[:, 3] < data[:, 4])
        assert np.all(data[:, 5:9] == np.rint(data[:, 5:9]))
        received = v[v[:, 0] == k, 1]
        bank = np.load(input_bank(k))
        print("Grid-scale support error", geometry(data, bank))
        expected = np.concatenate(
            [block for j in range(0, len(data), 2304) for block in batches(data, bank, j)]
        )
        np.testing.assert_array_equal(received, expected[: len(received)])
        assert np.unique(received).size == len(received)
        print(k, r["cores"], r["hits"], len(received), len(np.unique(data[received, 0])))
    print(
        "Aggregate CPU and elapsed seconds",
        *[sum(a[q] for a in outputs.values()) for q in ("cpu_s", "wall_s")],
    )
    print("Tasks, nodes, leaves, caps", *[pilot[k] for k in ("tasks", "nodes", "leaves", "caps")])


if __name__ == "__main__":
    main()
