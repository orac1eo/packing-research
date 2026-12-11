"""Post-hoc comparison of labelled and unlabelled representative graphs."""

from __future__ import annotations

import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from r4_pool import GraphGroups, adjacency, read_json, unpack, write_json


def main() -> None:
    run = Path(__file__).parent
    report = read_json(run / "report.json")
    groups = GraphGroups()
    labelled_to_unlabelled = defaultdict(list)
    sizes: Counter[int] = Counter()
    representative_graphs = []
    for rep in report["groups"]:
        positions, angles, _ = unpack(np.asarray(read_json(Path(rep["source"]))))
        labelled = adjacency(positions, angles)
        unlabelled = [["edge" if label else None for label in row] for row in labelled]
        group_id = groups.group(unlabelled)
        labelled_to_unlabelled[group_id].append(rep["group"])
        sizes[group_id] += rep["size"]
        representative_graphs.append({"labelled_group": rep["group"], "adjacency": labelled})

    write_json(
        run / "unlabelled.json",
        {
            "command": (
                "env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 "
                ".venv/bin/python experiments/runs/r4a_pool_screen/diagnose.py"
            ),
            "labelled_groups": len(report["groups"]),
            "unlabelled_groups": len(sizes),
            "groups": [
                {"id": group, "size": sizes[group], "labelled_groups": labelled_to_unlabelled[group]}
                for group in sizes
            ],
            "representative_graphs": representative_graphs,
        },
    )


if __name__ == "__main__":
    main()
