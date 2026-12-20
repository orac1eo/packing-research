"""Check the best below-target area rejection as a local negative control."""

import argparse
import json
import subprocess
import tempfile
import time
from hashlib import sha256
from pathlib import Path

from _ledger import now_utc
from box import LEADER, ROOT, chain, checked, digest, generate, poses, save, timing

from semipack.official import score_file


def main(out: Path):
    runs = Path("experiments/runs")
    inputs = {}
    for manifest in sorted(runs.glob("r28[bc]_s*/result.json")):
        best = json.loads(manifest.read_bytes())["nearest"]
        if best is not None:
            path = manifest.parent / "rejected.json"
            assert digest(path) == best["sha256"]
            inputs[path] = best["max_area"]
    selected = min(inputs, key=inputs.get)
    out.mkdir()
    save(
        out / "manifest.json",
        {
            "created_utc": now_utc(),
            "seed": "deterministic",
            "shared": "A calibration",
            "budget_cpu_s": 100,
            "target": LEADER,
            "width": 3,
            "hypothesis": "The nearest below-target area failure cannot be repaired in three absolute steps",
            "selected": str(selected),
            "inputs": {str(p): digest(p) for p in inputs},
            "sources": {
                str(p): digest(p)
                for p in [
                    Path("experiments/r28/negative.py"),
                    Path("experiments/r25/box.py"),
                    ROOT / "branch.cpp",
                    ROOT / "recheck.cpp",
                ]
            },
        },
    )
    start, cpu = time.monotonic(), timing()
    grid = poses(selected)
    official = score_file(selected)
    assert not official.valid
    cert = generate(grid, 3)
    save(out / "cuts.json", cert)
    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        for replay, src in enumerate(("branch.cpp", "recheck.cpp")):
            exe = Path(tmp) / "check"
            subprocess.run(["c++", "-O3", "-std=c++17", ROOT / src, "-o", exe], check=True)
            chain.cache_clear()
            data = checked(grid, cert, LEADER, 3, bool(replay))
            record = {"program": src, "sha256": sha256(data.encode()).hexdigest()}
            try:
                result = subprocess.check_output([exe], input=data, text=True, timeout=26)
                nodes, witness = map(int, result.splitlines()[0].split())
                record.update(nodes=nodes, witness=bool(witness))
            except subprocess.TimeoutExpired:
                record.update(timeout=True)
            rows.append(record)
    save(
        out / "result.json",
        {
            "rows": rows,
            "errors": official.errors,
            "wall_s": time.monotonic() - start,
            "cpu_s": timing() - cpu,
        },
    )
    print(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    main(parser.parse_args().out)
