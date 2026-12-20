"""Verify every saved grid checkpoint using the installed CLI and a dense audit."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

from semipack.audit import audit_file
from semipack.io import sha256_file


def verify_checkpoints(run: Path) -> None:
    records = []
    for path in sorted((run / "incumbents").glob("*.json")):
        if path.name.endswith((".audit.json", ".validation.json")):
            continue  # Skip audit and validation sidecars.
        cli = Path(sys.executable).with_name("semipack")
        result = subprocess.run([cli, "validate", path], capture_output=True, text=True, check=True)
        audit = audit_file(path)
        if audit["official"] != json.loads(result.stdout):
            raise ValueError(f"Inconsistent validation of {path}")
        records.append(
            {
                "file": str(path),
                "sha256": sha256_file(path),
                "official": audit["official"],
                "exact": audit["exact"],
                "strict_shape_status": audit["strict_shape_status"],
            }
        )
    (run / "checkpoint_audits.json").write_text(json.dumps(records, indent=2) + "\n")
    print(f"{run.name} passed {len(records)} audits")


if __name__ == "__main__":
    for directory in sys.argv[1:]:
        verify_checkpoints(Path(directory))
