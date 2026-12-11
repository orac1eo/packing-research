#!/usr/bin/env python
"""Round 4A comparison of graph-diverse and proxy-ranked archived states."""

from __future__ import annotations

import argparse
import hashlib
import json
import platform
import resource
import shutil
import subprocess
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from _ledger import ROOT, SCORER_COMMIT, now_utc, solver_digest
from check_isomorphism import isomorphic

from semipack import fast
from semipack.audit import audit_file
from semipack.geometry import PairTable, contact_features, pair_clearance
from semipack.io import read_candidate, sha256_file, write_candidate
from semipack.model import N_SHAPES, unpack
from semipack.tolerance import tolerance_polish

Adjacency = list[list[str | None]]
Signature = tuple[tuple[str, ...], ...]
RUNS = Path("experiments/runs")
POOLS = [RUNS / f"r2_pool_s{seed}" / "pool" for seed in (43, 44)]
TOL = 1e-3
SHORTLIST = 4
ROUNDS = 10
TARGET = 0.96e-6
PAIRS = PairTable.upper(N_SHAPES)
HYPOTHESIS = "A: a graph-diverse shortlist yields a lower verified radius than proxy alone"
THREADS = "OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1"
BUDGETS = {"screen": 300, "diverse": 120, "proxy": 120}


def read_json(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def write_json(path: Path, data: object) -> None:
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def outdir(stem: str, mode: str) -> Path:
    return RUNS / f"{stem}_{mode}"


def declare(stem: str) -> None:
    """Freeze the inputs, software, choices and hard limits before either arm runs."""
    solver = solver_digest()
    for mode, budget in BUDGETS.items():
        out = outdir(stem, mode)
        out.mkdir(parents=True)
        config = {
            "mode": mode,
            "archived_seeds": [43, 44],
            "target": TARGET,
            "rounds_per_member": ROUNDS,
            "shortlist_size": SHORTLIST,
            "tolerance": TOL,
            "sort": "(proxy_radius, path)",
            "grouping": "exact isomorphism of undirected near-contact edges labeled by feature pair",
            "fill": "first proxy for each group, then next unused proxies if needed",
            "budget_wall_s": budget,
            "processes": 1,
            "numerical_threads": 1,
            "random_seed": None,
        }
        command = f"env {THREADS} timeout {budget}s .venv/bin/python experiments/r4_pool.py"
        manifest = {
            "run_id": out.name,
            "created_utc": now_utc(),
            "hypothesis": HYPOTHESIS,
            "method": mode,
            "command": f"{command} {mode} --stem {stem}",
            "config": config,
            "config_sha256": hashlib.sha256(json.dumps(config, sort_keys=True).encode()).hexdigest(),
            "solver_revision": f"f042664+{sha256_file(Path(__file__))[:12]}",
            "solver_sha256": solver,
            "runner_sha256": sha256_file(Path(__file__)),
            "isomorphism_sha256": sha256_file(Path(__file__).with_name("check_isomorphism.py")),
            "scorer_commit": SCORER_COMMIT,
            "kernel": fast.kernel_name(),
            "hardware": {
                "platform": platform.platform(),
                "cpu": next(
                    line.split(":", 1)[1].strip()
                    for line in Path("/proc/cpuinfo").read_text().splitlines()
                    if line.startswith("model name")
                ),
            },
            "inputs": {str(pool / "index.json"): sha256_file(pool / "index.json") for pool in POOLS},
        }
        write_json(out / "manifest.json", manifest)


def adjacency(positions: np.ndarray, angles: np.ndarray) -> Adjacency:
    graph: Adjacency = [[None] * N_SHAPES for _ in range(N_SHAPES)]
    for contact in contact_features(positions, angles, PAIRS, tol=TOL):
        i, j = int(contact["i"]), int(contact["j"])
        kinds = sorted((str(contact["feature_i"]), str(contact["feature_j"])))
        graph[i][j] = graph[j][i] = "-".join(kinds)
    return graph


class GraphGroups:
    """Use vertex signatures to prune exact comparisons against representatives."""

    def __init__(self) -> None:
        self.buckets: dict[Signature, list[int]] = defaultdict(list)
        self.representatives: list[Adjacency] = []

    def group(self, graph: Adjacency) -> int:
        signature = tuple(sorted(tuple(sorted(label for label in row if label)) for row in graph))
        ids = self.buckets[signature]
        for group_id in ids:
            if isomorphic(graph, self.representatives[group_id]) is not None:
                return group_id
        group_id = len(self.representatives)
        ids.append(group_id)
        self.representatives.append(graph)
        return group_id


def elapsed(wall_start: float) -> dict[str, float]:
    children = resource.getrusage(resource.RUSAGE_CHILDREN)
    return {
        "wall_s": time.perf_counter() - wall_start,
        "cpu_s": time.process_time() + children.ru_utime + children.ru_stime,
    }


def screen(stem: str) -> None:
    start = time.perf_counter()
    out = outdir(stem, "screen")
    groups = GraphGroups()
    ranked = sorted(
        (float(entry["proxy_radius"]), pool / entry["file"])
        for pool in POOLS
        for entry in read_json(pool / "index.json")
    )
    assignments = []
    representatives = []
    with (out / "assignments.tsv").open("w", encoding="utf-8") as log:
        print("rank\tgroup\tproxy_radius\tsource", file=log)
        for rank, (proxy, path) in enumerate(ranked):
            positions, angles, _ = unpack(np.asarray(read_json(path)))
            group = groups.group(adjacency(positions, angles))
            print(f"{rank}\t{group}\t{proxy!r}\t{path}", file=log)
            assignments.append({"rank": rank, "group": group, "proxy_radius": proxy, "source": str(path)})
            if group == len(representatives):
                representatives.append(rank)
            if rank % 2000 == 0:
                print(f"Screened {rank + 1}/{len(ranked)}, groups {len(representatives)}", flush=True)

    diverse = representatives[:SHORTLIST]
    diverse.extend(rank for rank in range(SHORTLIST) if rank not in diverse)
    shortlists = {"diverse": diverse[:SHORTLIST], "proxy": list(range(SHORTLIST))}
    for mode, ranks in shortlists.items():
        shortlist = outdir(stem, mode)
        entries = []
        for rank in ranks:
            entry = assignments[rank]
            preserved = shortlist / f"state_{rank:05d}.json"
            shutil.copyfile(Path(entry["source"]), preserved)
            entries.append({**entry, "state": preserved.name, "state_sha256": sha256_file(preserved)})
        write_json(shortlist / "inputs.json", entries)

    counts = Counter(entry["group"] for entry in assignments)
    results = {
        "members": len(assignments),
        "groups": [{**assignments[rank], "size": counts[group]} for group, rank in enumerate(representatives)],
        "shortlists": {mode: [assignments[rank] for rank in ranks] for mode, ranks in shortlists.items()},
        **elapsed(start),
    }
    write_json(out / "report.json", results)
    print(f"Screened {len(assignments)} states into {len(counts)} groups", flush=True)


def refine(stem: str, mode: str) -> None:
    start = time.perf_counter()
    out = outdir(stem, mode)
    entries = read_json(out / "inputs.json")
    groups = GraphGroups()
    reference_path = Path("solutions/round1_strict.json")
    reference = read_candidate(reference_path)
    positions = np.array([[record["x"], record["y"]] for record in reference])
    angles = np.array([record["theta"] for record in reference])
    reference_group = groups.group(adjacency(positions, angles))
    results = []
    best = None
    for entry in entries:
        rank = entry["rank"]
        state = out / entry["state"]
        if sha256_file(state) != entry["state_sha256"]:
            raise ValueError(f"State checksum mismatch for {state}")
        print(f"Rank {rank}: {entry['source']} (input group {entry['group']})", flush=True)
        member_start = time.perf_counter()
        ref = tolerance_polish(
            np.asarray(read_json(state)), PAIRS, target=TARGET, rounds=ROUNDS,
            log=lambda line: print(line, flush=True),
        )
        result = {**entry, "score": None, "valid": False, "last_radius": ref.radius}
        if ref.placements is not None:
            candidate = out / f"candidate_{rank:05d}.json"
            sha = write_candidate(candidate, ref.placements)
            score = subprocess.run(
                [str(Path(sys.executable).with_name("semipack")), "validate", str(candidate)],
                capture_output=True, text=True, check=True,
            )
            check = json.loads(score.stdout)
            if not check["valid"] or check["score"] != ref.score:
                raise ValueError(f"Serialized score mismatch for {candidate}")
            serialized = read_candidate(candidate)
            positions = np.array([[record["x"], record["y"]] for record in serialized])
            angles = np.array([record["theta"] for record in serialized])
            group = groups.group(adjacency(positions, angles))
            clearance = float(pair_clearance(positions, angles, PAIRS).min())
            result.update(
                check, candidate=candidate.name, candidate_sha256=sha, polished_group=group,
                matches_round1=group == reference_group, minimum_clearance=clearance,
                strict_shape_status="strict" if clearance >= 0.0 else "overlapping",
            )
            if best is None or result["score"] < best["score"]:
                best = result
                shutil.copyfile(candidate, out / "candidate.json")
                write_json(out / "score.json", check)
        result["wall_s"] = time.perf_counter() - member_start
        results.append(result)
        write_json(out / "report.json", {"members": results, "best": best, **elapsed(start)})

    if best is not None:
        audit = audit_file(out / "candidate.json")
        write_json(out / "audit.json", audit)
    report = {
        "members": results,
        "starting_groups": sorted({entry["group"] for entry in entries}),
        "polished_groups": sorted({entry["polished_group"] for entry in results if entry["valid"]}),
        "reference": {"file": str(reference_path), "sha256": sha256_file(reference_path)},
        "best": best,
        **elapsed(start),
    }
    write_json(out / "report.json", report)
    print(json.dumps(report, indent=2), flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["declare", *BUDGETS])
    parser.add_argument("--stem", default="r4a_pool")
    args = parser.parse_args()
    if Path.cwd() != ROOT:
        parser.error(f"Run from {ROOT}")
    if args.mode == "declare":
        declare(args.stem)
    elif args.mode == "screen":
        screen(args.stem)
    else:
        refine(args.stem, args.mode)


if __name__ == "__main__":
    main()
