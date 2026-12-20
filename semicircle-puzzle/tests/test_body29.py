"""Replay exact integer narrowing and local contact masks for body 13."""

import json
from itertools import product
from pathlib import Path

import pytest

ROOT = Path("experiments/runs/r29b_body")


@pytest.fixture
def solver(monkeypatch):
    for folder in ("experiments", "experiments/r17c", "experiments/r25", "experiments/r29"):
        monkeypatch.syspath_prepend(folder)
    import body13

    return body13


def test_interval_signs(solver):
    rows = [
        {"neighbor": i, "coeff": v, "rhs": c}
        for i, (v, c) in enumerate([([2, 3, -1], 0), ([-1, -3, 2], -2), ([0, 1, 1], 2)])
    ]
    for case in solver.necessary(rows, 3):
        count = 0
        for point in product(range(-3, 4), repeat=3):
            count += all(
                sum(x * y for x, y in zip(point, rows[i]["coeff"], strict=True)) <= rows[i]["rhs"]
                for i in case["fixed"]
            )
        assert case["count"] == count


def test_conditional_certificates(solver):
    metadata = json.loads((ROOT / "manifest.json").read_text())
    for i, path in enumerate(metadata["cases"]):
        name = Path(path).parent.name + ".json"
        narrow = json.loads((ROOT / name).read_text())
        wide = json.loads((ROOT / "wide" / name).read_text())
        assert narrow["path"] == wide["path"] == path
        assert all(r["area_lower"] > solver.LIMIT for r in narrow["rows"] + wide["rows"])
        assert [r["neighbor"] for r in wide["rows"]] == [3, 7, 12, 14]
        assert {(r["axis"], r["sign"]) for r in wide["bounds"]} == set(product(range(3), (-1, 1)))
        for r in wide["bounds"]:
            assert all(isinstance(w, int) and w >= 0 for w in r["weights"])
            t = list(zip(r["weights"], wide["rows"], strict=True))
            mult = 10**9 * solver.F
            lhs = [sum(w * row["coeff"][j] for w, row in t) for j in range(3)]
            lhs[r["axis"]] -= mult * r["sign"]
            cap = sum(w * row["rhs"] for w, row in t) + 1024 * sum(map(abs, lhs))
            assert cap // mult == r["upper"] <= 64
        cases = solver.necessary(narrow["rows"], 64)
        assert cases == narrow["subsets"]
        if i:
            assert next(s for s in cases if s["fixed"] == [3, 7, 12, 14])["count"] == 0
        else:
            assert cases[-1]["allowed"] == [[0, 0, 0]]
