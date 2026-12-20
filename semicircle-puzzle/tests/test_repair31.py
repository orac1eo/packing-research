"""Check integer propagation and the conditional exclusions in round 31."""

import json
from pathlib import Path

import pytest


@pytest.fixture
def solver(monkeypatch):
    for folder in (
        "experiments",
        "experiments/r17c",
        "experiments/r25",
        "experiments/r29",
        "experiments/r31b",
    ):
        monkeypatch.syspath_prepend(folder)
    import repair31

    return repair31


def test_integral_odd_cycle(solver):
    # Each x_i + x_j = 1 has support at either endpoint, yet the triangle
    # forces x_i = 1/2. Propagation without branching would be inconclusive.
    walls = [[2, s, i, s, 0, 0, j, s, 0, 0] for i, j in ((3, 7), (7, 13), (3, 13)) for s in (-1, 1)]
    case = solver.search({"walls": walls, "contacts": []}, 1, (3, 7, 13))
    assert case["witness"] is None
    assert case["nodes"] > 1
    assert solver.search({"walls": walls[:-2], "contacts": []}, 1, (3, 7, 13))["witness"]


@pytest.mark.parametrize("name,width", [("joint", 16), ("tight", 32)])
def test_saved_exclusions(solver, name, width):
    root = Path(f"experiments/runs/r31b_{name}")
    results = json.loads((root / "result.json").read_text())["runs"]
    results = [r for r in results if r["width"] == width]
    assert [r["path"] for r in results] == list(map(str, solver.INPUTS))
    for case in results:
        proof = json.loads((root / case["proof"]).read_text())
        assert all(row[4] > solver.LIMIT for row in proof["contacts"])
        control = case["path"] == str(solver.FILE)
        if control:
            assert all(row[3] >= 0 for row in proof["contacts"])
            assert all(row[1] >= 0 for row in proof["walls"])
        for free, test in zip(solver.CASES, case["tests"], strict=True):
            actual = solver.search(proof, width, free)
            assert json.loads(json.dumps(actual)) == test
            residual = width == 32 and case["path"] == str(solver.INPUTS[2]) and free == solver.FREE
            assert (actual["witness"] is not None) == (control or residual)


def test_residual_area_certificates(solver):
    from geometry import patch

    root = Path("experiments/runs/r31b_cache")
    proof = json.loads((root.parent / "r31b_tight/r30b_s3003_32.json").read_text())
    grid = solver.poses(solver.INPUTS[2])
    assert solver.FREE[0] == 3 and 0 not in solver.FREE
    excluded = set()
    for witness, i, j, marks, minimum in json.loads((root / "certificates.json").read_text()):
        assert (i, j) == (3, 0)
        moved = grid.copy()
        moved[i] = tuple(x + y for x, y in zip(grid[i], witness[0], strict=True))
        polygons = [
            patch(
                moved[t],
                0,
                marks,
                moved[t][0] * solver.S // solver.U,
                moved[t][1] * solver.S // solver.U,
            )
            for t in (i, j)
        ]
        assert solver.area(*polygons) == minimum > solver.LIMIT
        excluded.add(tuple(witness[0]))
    assert len(excluded) == 45
    visited = []

    def replay(leaf):
        visited.append(tuple(leaf[0]))
        return visited[-1] in excluded

    case = solver.search(proof, 32, solver.FREE, replay)
    assert case["witness"] is None and case["nodes"] == 2365
    assert len(visited) == 1183 and set(visited) == excluded
