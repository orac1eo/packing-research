"""Reproduce the retained phases and compare canonical six-decimal angles.

Run from the project root with PYTHONPATH=experiments and the four numerical
thread environment variables set to 1.
"""

from __future__ import annotations

import json
import math
import subprocess
import sys
from pathlib import Path

from r5_area import State, write_report
from r7_contacts import contacts
from r11_recheck import StrictLattice
from r12_strict import CONFIG, INITIAL, SOURCE, expanded_bank

# isort: split
import numpy as np
from scipy.stats.qmc import Halton

from semipack.audit import audit_file
from semipack.io import read_candidate, sha256_file, write_candidate
from semipack.official import load_solution, score_file

OUT = Path(__file__).parent


def replay():
    reference = score_file(SOURCE).score
    states = [
        State(np.array(s["placements"]), np.zeros(2), s["radius"])
        for s in json.loads((OUT / "continuous.json").read_text())
    ]
    source_angles = np.array([s.theta for s in load_solution(SOURCE)])
    original = np.array(json.loads(INITIAL.read_text()))[:-1].reshape(3, 15).T
    angle = float(np.angle(np.mean(np.exp(1j * (original[:, 2] - source_angles)))))
    reports = []
    for line in (OUT / "grid.jsonl").read_text().splitlines():
        record = json.loads(line)
        mode = CONFIG["phase_order"].index(record["mode"])
        state = states[mode // 2]
        model = StrictLattice(state, contacts(state.placements, 1e-4))
        model.pose_grid = expanded_bank
        sampler = Halton(3, scramble=True, seed=CONFIG["seed"] + mode)
        sampler.fast_forward(record["phase"])
        sample = sampler.random(1)
        if mode % 2:
            local_angle = angle + (2 * sample[:, 2] - 1) * CONFIG["local_angle_half_width_rad"]
            sample[:, 2] = (local_angle / (2 * np.pi) + 0.5) % 1.0
        ceiling = (reference - state.radius) / 1e-6 + CONFIG["ceiling_slack_micro"]
        ok, _, rows = model.project(sample, CONFIG["choices"], ceiling)
        summary = {
            "mode": record["mode"],
            "phase": record["phase"],
            "original_sha256": record["sha256"],
            "previous_radius": reference,
            "assignment_found": bool(len(ok)),
        }
        if len(ok):
            path = OUT / f"replay_{record['file']}"
            digest = write_candidate(
                path, [dict(zip(("x", "y", "theta"), map(float, row), strict=True)) for row in rows[0]]
            )
            replay_score = score_file(path)
            summary.update(
                replay_sha256=digest,
                byte_identical=digest == record["sha256"],
                replay_valid=replay_score.valid,
                replay_score=replay_score.score,
            )
        reports.append(summary)
        if record["valid"] and record["score"] < reference:
            reference = record["score"]
    write_report(OUT / "replay.json", reports)


def canonical_check():
    original_path = OUT / "candidate.json"
    rows = read_candidate(original_path)
    canonical = [dict(row, theta=math.remainder(row["theta"], 2 * math.pi)) for row in rows]
    target = OUT / "canonical.json"
    write_candidate(target, canonical)
    cli = Path(sys.executable).with_name("semipack")
    proc = subprocess.run([cli, "validate", target], capture_output=True, text=True, check=False)
    (OUT / "canonical.validation.json").write_text(proc.stdout)
    (OUT / "canonical.validation.stderr").write_text(proc.stderr)
    audit = audit_file(target)
    write_report(OUT / "canonical.audit.json", audit)
    assert audit["official"] == json.loads(proc.stdout)
    write_report(
        OUT / "canonical_comparison.json",
        {
            "method": "Reduce each angle with math.remainder(theta, 2*pi), then write to six decimals",
            "original_sha256": sha256_file(original_path),
            "original_score": score_file(original_path).score,
            "original_angles_outside_principal_range": sum(abs(r["theta"]) > math.pi for r in rows),
            "original_max_abs_angle_rad": max(abs(r["theta"]) for r in rows),
            "canonical_sha256": sha256_file(target),
            "canonical_official": audit["official"],
            "canonical_exact": audit["exact"],
            "canonical_strict_shape_status": audit["strict_shape_status"],
            "postcheck_script_sha256": sha256_file(Path(__file__)),
        },
    )


if __name__ == "__main__":
    replay()
    canonical_check()
