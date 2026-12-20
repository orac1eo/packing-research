"""Prepare certified cuts without assuming a particular support triple."""

import argparse
import time
from pathlib import Path

from _ledger import now_utc
from box import FILE, LEADER, digest, family, generate, poses, save

ROOT = Path("experiments/runs")


def grid(frame: int):
    return family(frame)[0] if frame else poses(FILE)


def main(frame: int, out: Path):
    out.mkdir()
    start, cpu = time.monotonic(), time.process_time()
    p = grid(frame)
    save(
        out / "manifest.json",
        {
            "created_utc": now_utc(),
            "frame": frame,
            "grid": p,
            "seed": "deterministic",
            "hypothesis": "Width-seven certified cuts retain sufficient power",
            "budget_cpu_s": 90,
            "threads": 1,
            "target": LEADER,
            "sources": {
                str(f): digest(f)
                for f in (
                    Path(__file__).resolve().relative_to(Path.cwd()),
                    Path("experiments/r25/box.py"),
                    Path("experiments/r17c/geometry.py"),
                )
            },
        },
    )
    errors = []
    for k in (7, 4):
        try:
            cert = generate(p, k)
        except ValueError as exc:
            errors.append(str(exc))
            continue
        save(out / "cuts.json", cert)
        break
    save(
        out / "result.json",
        {
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.monotonic() - start,
            "errors": errors,
            "width": cert["width"] if (out / "cuts.json").exists() else None,
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("frame", type=int, choices=[0, 172, 229, 345])
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    main(args.frame, args.out or ROOT / f"r26a_{args.frame}")
