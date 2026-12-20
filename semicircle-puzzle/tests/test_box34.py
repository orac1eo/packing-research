"""Compare the integer checkers with exact enumeration on small center grids."""

import subprocess
from itertools import product
from pathlib import Path
from random import Random

import pytest


@pytest.fixture(scope="module", params=("domain", "sparse"))
def checker(request, tmp_path_factory):
    exe = tmp_path_factory.mktemp("box") / request.param
    subprocess.run(
        ["c++", "-std=c++17", "-O2", Path("experiments/r34") / f"{request.param}.cpp", "-o", exe],
        check=True,
    )
    return exe


def test_integer_boxes(checker):
    rng = Random(34)
    # Only the first three x coordinates move. Include triples and unary limits.
    for case in range(40):
        span = case % 3
        rows = []
        for _ in range(rng.randrange(3, 11)):
            terms = [
                (i, rng.choice([-3, -1, 1, 2])) for i in rng.sample(range(3), rng.randrange(1, 4))
            ]
            rows.append((terms, rng.randint(-4, 4)))
        if case == 0:
            # The original first option must remain reachable after sibling rollback.
            rows = [([(0, 1), (1, 1)], -2), ([(0, 1), (1, -1)], -2)]

        def valid(x, span=span, rows=rows):
            return (not span or max(x) - min(x) <= span) and all(
                sum(x[i] * c for i, c in terms) <= cap for terms, cap in rows
            )

        ok = any(valid(x + (0,)) for x in product(range(-2, 3), repeat=3))
        data = "2 0 0\n" * 3 + "0 0 0\n" * 12
        for terms, cap in rows:
            data += f"{len(terms)} {cap} " + " ".join(f"{i} {c} 0 0" for i, c in terms) + "\n"
        out = subprocess.check_output([checker, str(span)], text=True, input=data).split()
        assert bool(int(out[1])) == ok
        if ok:
            assert valid(list(map(int, out[2::3])))
