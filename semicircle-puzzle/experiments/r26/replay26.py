"""Rebuild the relative-width-four instances and replay with prefix masks."""

import argparse
import json
import subprocess
import tempfile
import time
from hashlib import sha256
from pathlib import Path

from _ledger import now_utc
from bounds26 import ROOT, dual_rows, encode, system
from geometry import chain
from proof import digest, save, timing

SOURCE = Path("experiments/r17c/recheck.cpp")


def main(out: Path):
    out.mkdir()
    start, cpu = time.monotonic(), timing()
    frames = (0, 172, 229, 345)
    save(
        out / "manifest.json",
        {
            "created_utc": now_utc(),
            "frames": frames,
            "seed": "deterministic",
            "budget_cpu_s": 600,
            "shared": "r26b",
            "method": "Independent prefix masks and corner replay",
            "files": {
                str(p): digest(p)
                for p in (
                    SOURCE,
                    Path(__file__).resolve().relative_to(Path.cwd()),
                    Path("experiments/r26/bounds26.py"),
                )
            },
        },
    )
    records = []
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "check"
        subprocess.run(["c++", "-O3", "-march=native", "-std=c++17", SOURCE, "-o", exe], check=True)
        for frame in frames:
            chain.cache_clear()
            a, b, k = system(frame, replay=True)
            a, b = dual_rows(a, b, k)
            data = encode(a, b, k.clip(max=4))
            result = json.loads((ROOT / f"r26b_retry_{frame}/result.json").read_bytes())[
                "relative4"
            ]
            assert result["sha256"] == sha256(data.encode()).hexdigest()
            nodes, ok = map(
                int, subprocess.check_output([exe], input=data, text=True, timeout=22).split()
            )
            assert not ok and result["status"] == "excluded"
            records.append(
                {"frame": frame, "nodes": nodes, "sha256": result["sha256"], "rows": len(a)}
            )
            print(records[-1], timing() - cpu, flush=True)
            save(out / f"check_{frame}.json", records[-1])
    save(
        out / "result.json",
        {"cases": records, "cpu_s": timing() - cpu, "wall_s": time.monotonic() - start},
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    main(parser.parse_args().out)
