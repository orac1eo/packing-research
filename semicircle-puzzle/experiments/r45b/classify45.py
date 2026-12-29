"""Replay only the archived failing tasks using each pilot task's original reduced basis."""

import argparse
import hashlib
import json
import resource
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
from audit45 import HERE, declare
from batch41 import complete, frames
from paired import RUNS, sha256_file, write_report
from pilot41 import OUT, input_bank, schedule
from project import unimodular
from projected45 import Projected
from rank45 import OUTPUT

from semipack.audit import audit_file
from semipack.io import round_placements, serialize

PILOT = RUNS / "r45b_pilot"
PREVIOUS = RUNS / "r42a_recover"
POSITIVE = RUNS / "r40c_s4002/incumbents"


def digest(p: np.ndarray) -> str:
    rows = [dict(zip(("x", "y", "theta"), r, strict=True)) for r in p]
    return hashlib.sha256(serialize(round_placements(rows)).encode()).hexdigest()


def check(path: Path, out: Path, valid: bool) -> dict:
    cli = Path(sys.executable).with_name("semipack")
    verdict = subprocess.run([cli, "validate", path], capture_output=True, text=True, check=False)
    (out / f"{path.stem}.validation.json").write_text(verdict.stdout)
    (out / f"{path.stem}.stderr").write_text(verdict.stderr)
    audit = audit_file(path)
    write_report(out / f"{path.stem}.audit.json", audit)
    assert verdict.returncode == int(not valid) and audit["official"]["valid"] == valid
    assert audit["official"] == json.loads(verdict.stdout)
    return audit


def classify(out: Path):
    schedules = [OUTPUT / "added0.npy", RUNS / "r45b_established/added1.npy"]
    files = [
        HERE / "projected45.py",
        HERE / "classify45.py",
        HERE / "pilot45.py",
        PREVIOUS / "leaves.json",
        OUT / "tasks0.npy",
        PILOT / "manifest.json",
        PILOT / "search.json",
        PILOT / "rejected.json",
        PILOT / "visited.npy",
        PILOT / "grid.jsonl",
        *sorted((PILOT / "incumbents").glob("*.json")),
        *sorted(POSITIVE.glob("*.json")),
        input_bank(0),
        input_bank(1),
        *schedules,
        *sorted(PREVIOUS.glob("trial_*.json")),
    ]
    declare(
        out,
        "Cross-check pilot visits and SHA-256 replays of known failures",
        "The previously rejected R41 tasks account for all pilot failures.",
        files,
        90,
        shared="72 unused CPU seconds from r45b_ranking and 18 from r45b_centroid",
    )
    start, cpu = time.monotonic(), time.process_time()
    cfg = json.loads((PILOT / "manifest.json").read_bytes())["config"]
    counts = json.loads((PILOT / "search.json").read_bytes())["counts"]
    visited = np.load(PILOT / "visited.npy")
    assert len(visited) == counts["tasks"] == len(np.unique(visited, axis=0))
    prefix = []
    for k in (0, 1):
        ids = visited[visited[:, 0] == k, 1]
        order = np.load(schedules[k])
        expected = np.concatenate(
            [order[p] for _, p in schedule(np.load(input_bank(k)), order, cfg)]
        )
        np.testing.assert_array_equal(ids, expected[: len(ids)])
        prefix.append(len(ids))
    archive = json.loads((PREVIOUS / "leaves.json").read_bytes())
    priority = np.load(OUT / "tasks0.npy")
    known = {}
    for event in archive:
        path = PREVIOUS / event["file"]
        assert sha256_file(path) == event["sha256"] and not event["valid"]
        key = int(priority[event["priority_index"]])
        known.setdefault(key, {})[event["sha256"]] = event["file"]
    bank = np.load(input_bank(0))
    g = Projected(0, cfg["spread"], cfg["trust"])
    g.pad[:] = cfg["pad"]
    g.pad[g.fixed_pairs] = cfg["fixed_pad"]
    last = None
    records = []
    for item in visited[visited[:, 0] == 0, 1]:
        row = bank[item // 6].copy()
        if last is None or abs(int(last[0]) - int(row[0])) > cfg["reuse"]:
            last = row.copy()
        if item not in known:
            continue
        g.last = (last[0],)
        g.transform = unimodular(g.fit @ frames(g, last[None])[2][0])
        row[10] = item % 6
        stats, poses = complete(g, row[None], cfg)
        for _, p in poses:
            sha = digest(p)
            records.append(
                {
                    "item": int(item),
                    "sha256": sha,
                    "archive": known[item].get(sha),
                    "basis_angle": int(last[0]),
                    "tree_nodes": int(stats[0, 0]),
                }
            )
    bad = PILOT / "rejected.json"
    audit = check(bad, out, False)
    old = {sha256_file(p): p.name for p in POSITIVE.glob("*.json")}
    passed = []
    for line in (PILOT / "grid.jsonl").read_text().splitlines():
        event = json.loads(line)
        path = PILOT / "incumbents" / event["file"]
        assert sha256_file(path) == event["sha256"]
        checked = check(path, out, event["valid"])
        passed.append(
            {
                "file": path.name,
                "archive": old.get(event["sha256"]),
                "sha256": event["sha256"],
                "official": checked["official"],
                "strict_shape_status": checked["strict_shape_status"],
            }
        )
    children = resource.getrusage(resource.RUSAGE_CHILDREN)
    n = sum(r["archive"] is not None for r in records)
    result = {
        "pilot_leaves": counts["leaves"],
        "visits": prefix,
        "archived_matches": n,
        "positive_matches": sum(r["archive"] is not None for r in passed),
        "unexplained": counts["leaves"] - n - len(passed),
        "checked": passed,
        "rejected_sha256": sha256_file(bad),
        "official": audit["official"],
        "strict_shape_status": audit["strict_shape_status"],
        "records": records,
        "cpu_s": time.process_time() - cpu + children.ru_utime + children.ru_stime,
        "wall_s": time.monotonic() - start,
    }
    write_report(out / "result.json", result)
    print({k: v for k, v in result.items() if k != "records"})


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=RUNS / "r45b_classify")
    classify(parser.parse_args().out)
