"""Check recorded input hashes and output bank hashes with the standard library."""

import hashlib
import json
from pathlib import Path

RUNS = Path("experiments/runs")


def check(path: Path, digest: str) -> None:
    with path.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != digest:
            raise ValueError(f"Hash mismatch for {path}")


def main() -> None:
    cpu, wall = 0.0, 0.0
    for name in (
        "supports",
        "partition",
        "arcs",
        "rank",
        "double",
        "ablate",
        "closest",
        "closest_fixed",
    ):
        folder = RUNS / f"r46b_{name}"
        manifest = json.loads((folder / "manifest.json").read_bytes())
        result = json.loads((folder / "result.json").read_bytes())
        for path, digest in manifest["inputs"].items():
            if name == "closest" and path == "experiments/r46b/closest46.py":
                path = "experiments/r46b/closest46.original.txt"
            check(Path(path), digest)
        if name == "closest_fixed":
            old = json.loads((RUNS / "r46b_closest/result.json").read_bytes())
            if old["records"] != result["records"]:
                raise ValueError("Unexpected change after lint fix")
        if name == "rank":
            for x in result["records"]:
                for band in ("broad", "narrow"):
                    path = folder / f"{band}{x['branch']}.npy"
                    check(path, x[band]["new_schedule_sha256"])
        cpu += result["cpu_s"]
        wall += result["wall_s"]
        print(name, len(manifest["inputs"]), result["cpu_s"], result["wall_s"])
    print("CPU and elapsed seconds", cpu, wall)
    if cpu > 650:
        raise ValueError("Exceeded the round budget")


if __name__ == "__main__":
    main()
