"""Recheck all slope certificates and the envelope at every signed tilt."""

import json
from pathlib import Path


def test_tilt_cuts(monkeypatch):
    for folder in ("", "r25", "r17c", "r29", "r31b", "r34a"):
        monkeypatch.syspath_prepend(str(Path("experiments") / folder))
    import tilt34 as solver

    root = solver.proof.RUNS / "r34a_slopes"
    results = json.loads((root / "result.json").read_text())
    assert list(results["cases"]) == ["0", "172", "229", "345"]
    for frame, rows in results["scan"].items():
        source, prior = solver.files(int(frame))
        grid = solver.proof.poses(source)
        old = json.loads(prior.read_text())["contacts"][0]
        a, b, c, e = old[2]
        assert len(rows) == 34
        for i, j, g, rhs, minimum, _ in rows:
            assert (i, j) == (0, 3)
            assert g[:2] == [a, b] and sum(g[2:]) == c + e
            assert solver.check(grid[i], grid[j], g, rhs) == minimum > solver.proof.LIMIT
            if frame == "0":
                assert rhs >= 0
        active = results["cases"][frame]
        assert solver.envelope(rows) == active
        for h in range(-14, 15):
            upper = min(r[3] - r[2][2] * h for r in rows)
            assert upper == min(r[3] - r[2][2] * h for r in active)
            assert upper < old[3] - c * h
