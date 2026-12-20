"""Compare continuous contact graphs and validate one rounded control per seed."""

import csv
import hashlib
import json
import resource
import subprocess
import sys
import time
from datetime import UTC, datetime
from pathlib import Path

import numpy as np

from semipack.audit import audit_file
from semipack.fast import soft_relax_c
from semipack.geometry import PairTable, containment, pair_clearance
from semipack.io import read_candidate, sha256_file, write_candidate
from semipack.search import random_state

PAIRS = PairTable.upper(15)
REFERENCE = Path("solutions/round12_continuous.json")


def signature(
    z: np.ndarray, center: np.ndarray, radius: float, tol: float = 1e-4
) -> tuple[str, int, int]:
    """Color refinement. Different signatures imply distinct threshold graphs."""
    p, t = z[:, :2], z[:, 2]
    mask = pair_clearance(p, t, PAIRS) <= tol
    wall = containment(p, t, center) >= radius - tol
    adj = [[] for _ in z]
    for i, j in zip(PAIRS.i[mask], PAIRS.j[mask], strict=True):
        adj[i].append(j)
        adj[j].append(i)
    labels = wall.astype(int).astype(str).tolist()
    for _ in range(5):
        labels = [
            hashlib.sha256((c + "".join(sorted(labels[j] for j in adj[i]))).encode()).hexdigest()
            for i, c in enumerate(labels)
        ]
    return (
        hashlib.sha256("".join(sorted(labels)).encode()).hexdigest()[:20],
        int(mask.sum()),
        int(wall.sum()),
    )


def graph_table(root: Path) -> list:
    table = []
    for path in sorted(root.glob("layout_*.json")):
        obj = json.loads(path.read_text())
        graph, edges, wall = signature(
            np.array(obj["placements"]), np.array(obj["center"]), obj["radius"]
        )
        table.append([obj["radius"], path.name, graph, edges, wall, obj["min_clearance"]])
    return sorted(table)


def replay_starts(root: Path) -> list:
    """Hold each initial layout fixed and replace temporary margins with zero."""
    seed = json.loads((root / "manifest.json").read_text())["seed"]
    rng = np.random.default_rng(seed)
    rows = []
    with (root / "history.tsv").open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for _ in range(10):
            row = next(reader)
            x = random_state(rng)
            scale = float(rng.choice([0.0, 0.03, 0.08, 0.15]))
            assert scale == float(row["margin_scale"]) and row["move"] == "restart"
            original = control = x
            if scale:
                shifts = rng.uniform(-scale, scale, 15)
                original, _ = soft_relax_c(x, (1.0, 12.0), 65, shifts[PAIRS.i] + shifts[PAIRS.j])
                control, _ = soft_relax_c(x, (1.0, 12.0), 65, 0.0)
            full, zero = [
                soft_relax_c(start, (1.0, 10.0, 100.0, 1000.0), 105, 0.0)[0][-1]
                for start in [original, control]
            ]
            assert abs(full - float(row["proxy"])) < 1e-10
            rows.append(
                {
                    "trial": int(row["trial"]),
                    "scale": scale,
                    "proxy": full,
                    "zero_margin_proxy": zero,
                }
            )
    return rows


def main(root: Path) -> None:
    start, cpu = time.monotonic(), time.process_time()
    assert (root / "result.json").exists()
    with (root / "control_manifest.json").open("x") as handle:
        json.dump(
            {
                "source": sha256_file(__file__),
                "timestamp_utc": datetime.now(UTC).isoformat(),
                "reference": sha256_file(REFERENCE),
                "input": sha256_file(root / "result.json"),
                "budget_cpu_s": 30,
                "ablation": "first ten random starts, replace temporary margins by zero",
                "selection": "smallest MEC with pair penetration at most 1e-6",
            },
            handle,
            indent=2,
        )
    replay = replay_starts(root)
    table = graph_table(root)
    reference = signature(
        np.array([[p[k] for k in ("x", "y", "theta")] for p in read_candidate(REFERENCE)]),
        np.zeros(2),
        2.948680783872,
    )
    selected = next(row for row in table if row[-1] >= -1e-6)
    obj = json.loads((root / selected[1]).read_text())
    path = root / "candidate.json"
    digest = write_candidate(path, [{"x": x, "y": y, "theta": t} for x, y, t in obj["placements"]])
    cli = subprocess.run(
        [".venv/bin/semipack", "validate", str(path)], text=True, capture_output=True, check=False
    )
    report = audit_file(path)
    (root / "audit.json").write_text(json.dumps(report, indent=2) + "\n")

    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    result = {
        "reference": reference,
        "ablation": replay,
        "distinct_graph_signatures": len({r[2] for r in table}),
        "selected": selected,
        "sha256": digest,
        "cli": cli.stdout,
        "stderr": cli.stderr,
        "exit": cli.returncode,
        "official": report["official"],
        "strict": report["exact"]["strict_nonoverlap"],
        "wall_s": time.monotonic() - start,
        "cpu_s": time.process_time() - cpu + usage.ru_utime + usage.ru_stime,
        "columns": ["mec", "file", "signature", "pairs", "wall", "min_clearance"],
        "layouts": table,
    }
    (root / "control.json").write_text(json.dumps(result, indent=2) + "\n")
    print(root, selected, result["official"], result["distinct_graph_signatures"])


if __name__ == "__main__":
    main(Path(sys.argv[1]))
