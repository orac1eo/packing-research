"""Enumerate cliques with a greedy coloring bound on small orbit dictionaries."""

import json
import sys
import time
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
from r44c.search import SOURCES, base, library, save

from semipack.io import sha256_file


class Cliques:
    def __init__(self, adjacency: np.ndarray, deadline: float):
        """Use a symmetric compatibility graph with no self edges."""
        self.edges = [
            int.from_bytes(b, "little") for b in np.packbits(adjacency, axis=1, bitorder="little")
        ]
        self.deadline = deadline
        self.nodes = 0

    def visit(self, path: tuple[int, ...], available: int, need: int):
        """Branch in reverse color order, pruning prefixes with too few colors."""
        self.nodes += 1
        if self.nodes % 1024 == 0 and time.process_time() > self.deadline:
            raise TimeoutError
        if need == 0:
            yield path
            return
        if available.bit_count() < need:
            return
        color = 0
        order = []
        uncolored = available
        while uncolored:
            same = uncolored
            color += 1
            while same:
                bit = same & -same
                vertex = bit.bit_length() - 1
                same ^= bit
                same &= ~self.edges[vertex]
                uncolored ^= bit
                if color >= need:
                    order.append((bit, vertex))
        for bit, vertex in reversed(order):
            available ^= bit
            yield from self.visit(path + (vertex,), available & self.edges[vertex], need - 1)


def enumerate_anchored(cost: np.ndarray, n: int, threshold: float, budget: float) -> dict:
    adjacency = cost <= threshold**2
    assert np.array_equal(adjacency, adjacency.T)
    assert not np.any(adjacency.diagonal())
    # Use both reflected and ordinary phases in the same finite group.
    # Place the least template of each clique at its identity phase.
    # A common inverse action preserves the numerical graph. Check this here.
    i = np.arange(len(cost)).reshape(-1, 2, n)
    rotate = np.roll(i, 1, axis=2).ravel()
    reflect = i[:, ::-1, :][:, :, -np.arange(n)].ravel()
    for p in (rotate, reflect):
        assert np.array_equal(adjacency, adjacency[np.ix_(p, p)])
    generator = Cliques(adjacency, time.process_time() + budget)
    solutions = []
    complete = False
    try:
        for anchor in range(0, len(cost), 2 * n):
            pool = generator.edges[anchor] & (-1 << anchor)
            for ids in generator.visit((anchor,), pool, 14):
                solutions.append(sorted(ids))
                if len(solutions) >= 500:
                    raise TimeoutError
        complete = True
    except TimeoutError:
        pass
    return {
        "n": n,
        "threshold": threshold,
        "complete": complete,
        "nodes": generator.nodes,
        "anchored": len(solutions),
        "reused": sum(len({j // (2 * n) for j in q}) < 15 for q in solutions),
        "solutions": solutions,
    }


def main(out: Path) -> None:
    out.mkdir()
    budget = 22
    grids = [4, 6, 8, 12, 16]
    depths = [1e-8, 0.015]
    paths = [
        Path(__file__),
        Path(__file__).with_name("search.py"),
        *SOURCES,
        Path("src/semipack/geometry.py"),
    ]
    save(
        out / "manifest.json",
        {
            "timestamp_utc": datetime.now(UTC).isoformat(),
            "hypothesis": "Smaller dihedral dictionaries yield no repeated-template 15-clique at very low penetration.",
            "method": "Bitset clique enumeration with inverse-action anchoring and greedy coloring",
            "source": sha256_file(__file__),
            "hashes": {str(f): sha256_file(f) for f in paths},
            "seed": "deterministic",
            "grids": grids,
            "depths": depths,
            "max_cpu_s_per_case": 2,
            "max_anchored": 500,
            "threads": 1,
            "budget_cpu_s": budget,
        },
    )
    start, cpu = time.monotonic(), time.process_time()
    rows = []
    with (out / "stdout.log").open("x") as fp:
        for n in grids:
            for src in SOURCES:
                if time.process_time() - cpu > budget - 1:
                    break
                _, cost = library(base(src), n)
                for d in depths:
                    remaining = budget - 1 - (time.process_time() - cpu)
                    if remaining <= 0.0:
                        break
                    ns = time.process_time()
                    result = enumerate_anchored(cost, n, d, min(2.0, remaining))
                    result["source"] = src.name
                    result["cpu_s"] = time.process_time() - ns
                    rows.append(result)
                    print(
                        json.dumps({k: v for k, v in result.items() if k != "solutions"}),
                        file=fp,
                        flush=True,
                    )
    save(
        out / "result.json",
        {
            "rows": rows,
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.monotonic() - start,
        },
    )


if __name__ == "__main__":
    main(Path(sys.argv[1]))
