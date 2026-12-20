"""Check the five-body propagation and a jointly moving diameter certificate."""

import json
from pathlib import Path


def test_release_replay(monkeypatch):
    for name in ("", "r25", "r17c", "r29", "r31b", "r33a"):
        monkeypatch.syspath_prepend(str(Path("experiments") / name))
    from release import FREE, INPUTS, K, old, triangle

    root = old.RUNS / "r33a_tight"
    runs = json.loads((root / "result.json").read_text())["runs"]
    assert FREE == (0, 3, 7, 13, 14) and K == 32
    for record, path in zip(runs, INPUTS, strict=True):
        assert record["path"] == str(path)
        proof = json.loads((root / record["proof"]).read_text())
        test = old.search(proof, K, FREE)
        assert json.loads(json.dumps(test)) == record["test"]
        assert all(r[4] > old.LIMIT for r in proof["contacts"])
        if path == old.FILE:
            assert all(r[3] >= 0 for r in proof["contacts"])
            assert all(r[1] >= 0 for r in proof["walls"])
            assert test["witness"] is not None
        else:
            assert test["nodes"] == 1 and test["witness"] is None
        if path == old.INPUTS[2]:
            grid = old.poses(path)
            p, q = grid[3], grid[0]
            slopes = [r for r in proof["contacts"] if r[:2] == [3, 0]]
            assert len(slopes) == 6
            for _, _, g, rhs, least, _ in slopes:
                assert old.certify(p, q, triangle(p), triangle(q), g, rhs, K, True) == least
