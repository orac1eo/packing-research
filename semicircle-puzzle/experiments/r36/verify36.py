"""Verify both decimal witnesses with rational arithmetic and no external packages."""

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from r12_certificate import verify

ROOT = Path(__file__).resolve().parents[1] / "runs" / "r36a_strict"
BOUND = "2.948680774624"


def check(folder: Path, key: str) -> int:
    proof = json.loads((folder / f"certificate_{key}.json").read_bytes())
    if proof["radius"] != BOUND or proof["center"] != ["0", "0"]:
        raise ValueError("Wrong radius or center")
    gap = verify((folder / f"{key}.json").read_bytes(), proof)
    if gap != proof["gap_units_1e-15"] or gap < 1996:
        raise ValueError("Wrong separation bound")
    return gap


if __name__ == "__main__":
    for key in "ab":
        print(f"{key} verified all 105 pairs with gap >= {check(ROOT,key)}e-15 and R <= {BOUND}")
