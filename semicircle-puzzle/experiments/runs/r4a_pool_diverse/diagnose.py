"""Read-only contact-graph sensitivity check for the refined rank-six state."""

from __future__ import annotations

import sys
from itertools import combinations
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from check_isomorphism import graph, isomorphic
from r4_pool import write_json

from semipack.audit import audit_file


def main() -> None:
    run = Path("experiments/runs/r4a_pool_diverse")
    candidate = run / "candidate_00006.json"
    paths = {
        "rank_6": candidate,
        "round_1": Path("solutions/round1_strict.json"),
        "public_witness": Path("solutions/published_rorz.json"),
    }
    results = []
    for tolerance in (1e-4, 1e-3, 2e-3):
        labelled = {name: graph(path, tolerance)[0] for name, path in paths.items()}
        unlabelled = {
            name: [["edge" if label else None for label in row] for row in adjacency]
            for name, adjacency in labelled.items()
        }
        results.append(
            {
                "tolerance": tolerance,
                "edges": {
                    name: sum(label is not None for row in adjacency for label in row) // 2
                    for name, adjacency in labelled.items()
                },
                "pairs": [
                    {
                        "a": a, "b": b,
                        "isomorphic_labelled": isomorphic(labelled[a], labelled[b]) is not None,
                        "isomorphic_unlabelled": isomorphic(unlabelled[a], unlabelled[b]) is not None,
                    }
                    for a, b in combinations(paths, 2)
                ],
            },
        )
    write_json(
        run / "contact_comparison.json",
        {
            "command": (
                "env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 "
                ".venv/bin/python experiments/runs/r4a_pool_diverse/diagnose.py"
            ),
            "files": {name: str(path) for name, path in paths.items()},
            "results": results,
        },
    )
    write_json(run / "audit_00006.json", audit_file(candidate))


if __name__ == "__main__":
    main()
