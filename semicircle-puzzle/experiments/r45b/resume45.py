"""Complete the second branch after the conservative first-branch CPU guard."""

import argparse
import time
from pathlib import Path

from audit45 import HERE, declare
from paired import RUNS, write_report
from priority41 import OUT, SUPPORT, input_bank
from rank45 import CONTROLS, OUTPUT, branch


def main(out: Path):
    files = [HERE / f"{name}45.py" for name in ("resume", "rank", "check", "marginal")]
    files += [CONTROLS, OUTPUT / "result.json", input_bank(1), OUT / "tasks1.npy"]
    declare(
        out,
        "Complete translation ranking for the established branch",
        "Marginalizing translation replaces at least 10 percent of the top 30000 in branch one.",
        files,
        112,
        target=SUPPORT,
        bank_rows=180000,
        tilts=6,
        kept=80000,
        priority="extra volume times the original integer phase weight",
    )
    start, cpu = time.monotonic(), time.process_time()
    result = branch(1, out)
    write_report(
        out / "result.json",
        {
            "records": [result],
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.monotonic() - start,
        },
    )
    print(result, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=RUNS / "r45b_established")
    main(parser.parse_args().out)
