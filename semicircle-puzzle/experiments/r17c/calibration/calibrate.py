import json
import sys
from pathlib import Path

from r16_box import BOUND, WALL, M, triples
from setup import gradients


def problem(k):
    s = 10**7
    data = [(2 * k if i != 1 else 0, 2 * k if i != 1 else 0, k) for i in range(15)]
    for i, j, b, g in gradients():
        a, d, c, e = map(round, s * g)
        if abs(c) < 100:
            c = 0
        if abs(e) < 100:
            e = 0
        data.append((2, round((b + 0.001) * s), i, a, d, c, j, -a, -d, e))
    proof = json.loads(Path("experiments/runs/r16a_box/proof.json").read_text())
    for ids, w in triples(proof["normals"]):
        rhs = 0
        row = {}
        for z, v in zip(ids, w, strict=True):
            l = proof["lower"][z]
            rhs += v * (BOUND * 10**6 * M - l[13])
            a, d = proof["normals"][z]
            x = row.setdefault(WALL[z], [0] * 3)
            for h, c in enumerate([a, d, l[14] - l[13]]):
                x[h] += v * c
        q = sum(w) * M / s
        data.append(
            (
                len(row),
                round(rhs / q + 0.0001 * s),
                *[y for i, x in row.items() for y in [i, *[round(a / q) for a in x]]],
            )
        )
    return "".join(" ".join(map(str, row)) + "\n" for row in data)


if __name__ == "__main__":
    print(problem(int(sys.argv[1])))
