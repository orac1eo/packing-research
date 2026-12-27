"""Compare pilot checkpoints and recheck each selected printed file independently."""

import csv
import json
import resource
import subprocess
import sys
import time
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
from r35b.control import signature
from r44c.search import SOURCES, N, base, save

from semipack.audit import audit_file
from semipack.io import sha256_file, write_candidate


def validate(out: Path, name: str, obj: dict) -> dict:
    path = out / f"{name}.json"
    rows = [dict(zip(("x", "y", "theta"), z, strict=True)) for z in obj["placements"]]
    digest = write_candidate(path, rows)
    cli = subprocess.run(
        [".venv/bin/semipack", "validate", str(path)], check=False, text=True, capture_output=True
    )
    save(
        out / f"{name}_cli.json",
        {"exit": cli.returncode, "stdout": json.loads(cli.stdout), "stderr": cli.stderr},
    )
    report = audit_file(path)
    assert json.loads(cli.stdout) == report["official"]
    save(out / f"{name}_audit.json", report)
    return {
        "path": str(path),
        "sha256": digest,
        "official": report["official"],
        "strict_shape_status": report["strict_shape_status"],
        "exact": report["exact"],
    }


def compare(root: Path, out: Path) -> None:
    out.mkdir()
    start, cpu = time.monotonic(), time.process_time()
    result = root / "result.json"
    paths = [
        Path(__file__),
        result,
        *SOURCES,
        Path("experiments/r35b/control.py"),
        Path("src/semipack/audit.py"),
    ]
    save(
        out / "manifest.json",
        {
            "timestamp_utc": datetime.now(UTC).isoformat(),
            "seed": "deterministic",
            "threads": 1,
            "hypothesis": "A new centroid fingerprint near the record has a distinct threshold graph.",
            "method": "Compare sorted centroid distances and near-neighbor graphs. Validate best eligible print per treatment and best distinct reuse print.",
            "source": sha256_file(__file__),
            "hashes": {str(p): sha256_file(p) for p in paths},
            "budget_cpu_s": 50,
        },
    )
    table = []
    refs = [signature(base(p), np.zeros(2), 2.948680774624) for p in SOURCES]
    for filename, digest in json.loads(result.read_text())["checkpoint_sha256"].items():
        path = root / filename
        assert sha256_file(path) == digest
        obj = json.loads(path.read_text())
        sig = signature(np.array(obj["placements"]), np.array(obj["center"]), obj["radius"])
        table.append(
            {
                "file": filename,
                "mode": filename.split("_")[0],
                "types": len({v // (2 * N) for v in obj["ids"]}),
                "radius": obj["radius"],
                "min_clearance": obj["min_clearance"],
                "distance": min(obj["fingerprint_distances"]),
                "signature": sig,
                "different_graph": sig not in refs,
            }
        )
    table.sort(key=lambda r: r["radius"])
    eligible = [r for r in table if r["min_clearance"] >= -1e-6]
    selected = {}
    checked = {}
    for key in ("reuse", "fixed", "different"):
        choices = [
            r
            for r in eligible
            if (
                r["mode"] == key
                if key != "different"
                else r["types"] < 15 and r["distance"] > 0.002
            )
        ]
        for row in choices[:2]:
            name = row["file"]
            if name not in checked:
                checked[name] = validate(
                    out, Path(name).stem, json.loads((root / name).read_text())
                )
            if checked[name]["official"]["valid"]:
                selected[key] = name
                break
    with (root / "history.tsv").open() as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    free, fixed = rows[::2], rows[1::2]
    assert len(free) == len(fixed)
    wins = [float(a["energy"]) - float(b["energy"]) for a, b in zip(free, fixed, strict=True)]
    stats = {
        "paired_trials": len(free),
        "reuse_lower_energy": sum(d < -1e-10 for d in wins),
        "fixed_lower_energy": sum(d > 1e-10 for d in wins),
        "modes": {
            name: {
                "median_depth": float(np.median([float(r["max_depth"]) for r in half])),
                "minimum_depth": min(float(r["max_depth"]) for r in half),
                "graph_signatures": len({r["signature"] for r in table if r["mode"] == name}),
                "near_different": [
                    r["file"]
                    for r in eligible
                    if r["mode"] == name
                    and r["radius"] < 2.948981
                    and r["different_graph"]
                    and r["distance"] > 0.002
                ],
            }
            for name, half in zip(("reuse", "fixed"), (free, fixed), strict=True)
        },
    }
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    save(
        out / "result.json",
        {
            "input": str(root),
            "references": refs,
            "stats": stats,
            "selected": selected,
            "checked": checked,
            "table": table,
            "cpu_s": time.process_time() - cpu + usage.ru_utime + usage.ru_stime,
            "wall_s": time.monotonic() - start,
        },
    )


if __name__ == "__main__":
    compare(Path(sys.argv[1]), Path(sys.argv[2]))
