"""The alternate graph needs a free body-8 angle and two distinct failed contacts."""

import json
from pathlib import Path

RUNS = Path("experiments/runs")


def read(path):
    return json.loads((RUNS / path).read_bytes())


def violations(x):
    rows = read("r42b_cuts/cuts.json")["contacts"] + read("r42b_local/extra.json")
    active = set()
    for i, j, (a, b, c, d), rhs, *_ in rows:
        u, v, t = x[3 * i : 3 * i + 3]
        p, q, h = x[3 * j : 3 * j + 3]
        if a * (u - p) + b * (v - q) + c * t + d * h > rhs:
            active.add((i, j))
    return active


def test_alternate_graph():
    assert violations([0] * 45) == {(4, 10), (9, 14), (12, 14)}
    contacts = read("r42b_cuts/cuts.json")["contacts"]
    assert any((i, j) == (8, 9) and g[2] for i, j, g, *_ in contacts)


def test_minimal_failed_contact_set():
    controls = read("r42b_confirm/result.json")["controls"]
    assert {tuple(c["failed"]) for c in controls} == {(4, 10), (12, 14)}
    for c in controls:
        x = c["witness"]
        assert len(x) == 45 and max(map(abs, x)) <= 3 and x[3:5] == [0, 0]
        assert violations(x) == {tuple(c["failed"])}
