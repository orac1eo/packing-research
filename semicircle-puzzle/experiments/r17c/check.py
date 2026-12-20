"""Check stored cuts and replay the finite search through a second implementation."""

from __future__ import annotations

import argparse
import json
import subprocess
import tempfile
from pathlib import Path

from proof import BOUND, OUT, ROOT, Q, instance, sha256, source


def verify(path: Path, width: int) -> None:
    poses = source()
    proof = json.loads((path / "proof.json").read_bytes())
    if proof["width"] != width or len(proof["contacts"]) != 30:
        raise ValueError("Changed box or contacts")
    result = json.loads((path / "result.json").read_bytes())
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "check"
        subprocess.run(["c++", "-std=c++17", "-O3", ROOT / "recheck.cpp", "-o", exe], check=True)
        for bound, expected in ((BOUND, 0), (Q("2.948526931600"), 1)):
            rows = instance(poses, proof, bound, bound == BOUND)
            if bound == BOUND and sha256(rows.encode()).hexdigest() != result["sha256"]:
                raise ValueError("Constraint digest mismatch")
            proc = subprocess.run([exe], input=rows, text=True, capture_output=True, check=True)
            nodes, witness = map(int, proc.stdout.split())
            if witness != expected:
                raise ValueError("Unexpected search result")
            if not witness and nodes != result["nodes"]:
                raise ValueError("Node count differs")
            print(
                f"width {width} verified at {bound}, nodes {nodes}, witness {witness}", flush=True
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("width", choices=[3, 4], type=int)
    k = parser.parse_args().width
    verify(OUT / ("main" if k == 3 else "wide"), k)
