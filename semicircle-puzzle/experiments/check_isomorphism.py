#!/usr/bin/env python
"""Pairwise labelled contact-graph isomorphism of candidate files (round 2, H9).

Two candidates are considered the same basin when their contact graphs are
isomorphic with matching contact types (arc-arc, arc-flat, flat-flat).  Only
file paths and graph statistics are written; no candidate coordinates are
copied into the report.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import numpy as np

from semipack.geometry import PairTable, contact_features
from semipack.io import read_candidate


def graph(path: Path, tol: float) -> tuple[list[list[str | None]], dict[str, int]]:
    """Labelled contact graph: adjacency with the contact type on every edge."""
    data = read_candidate(path)
    P = np.array([[float(d["x"]), float(d["y"])] for d in data])
    TH = np.array([float(d["theta"]) for d in data])
    n = len(P)
    pairs = PairTable.upper(n)
    adj: list[list[str | None]] = [[None] * n for _ in range(n)]
    kinds: dict[str, int] = {}
    for c in contact_features(P, TH, pairs, tol=tol):
        i, j = int(c["i"]), int(c["j"])
        a, b = sorted((str(c["feature_i"]), str(c["feature_j"])))
        label = f"{a}-{b}"
        adj[i][j] = adj[j][i] = label
        kinds[label] = kinds.get(label, 0) + 1
    return adj, kinds


def isomorphic(a: list[list[str | None]], b: list[list[str | None]]) -> list[int] | None:
    """Backtracking search for a label-preserving isomorphism."""
    n = len(a)
    deg_a = [sum(1 for v in row if v is not None) for row in a]
    deg_b = [sum(1 for v in row if v is not None) for row in b]
    order = sorted(range(n), key=lambda v: -deg_a[v])
    mapping: dict[int, int] = {}
    used: set[int] = set()

    def backtrack(idx: int) -> bool:
        if idx == n:
            return True
        u = order[idx]
        for v in range(n):
            if v in used or deg_b[v] != deg_a[u]:
                continue
            if all(a[u][u2] == b[v][v2] for u2, v2 in mapping.items()):
                mapping[u] = v
                used.add(v)
                if backtrack(idx + 1):
                    return True
                del mapping[u]
                used.remove(v)
        return False

    return [mapping[u] for u in range(n)] if backtrack(0) else None


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--tol", type=float, default=1e-3)
    ap.add_argument("paths", nargs="+")
    args = ap.parse_args()

    graphs = []
    for p in args.paths:
        adj, kinds = graph(Path(p), args.tol)
        edges = sum(1 for row in adj for v in row if v is not None) // 2
        graphs.append({"path": p, "edges": edges, "kinds": kinds, "adj": adj})

    pairs = []
    for i in range(len(graphs)):
        for j in range(i + 1, len(graphs)):
            m = isomorphic(graphs[i]["adj"], graphs[j]["adj"])
            pairs.append(
                {
                    "a": graphs[i]["path"],
                    "b": graphs[j]["path"],
                    "edges": [graphs[i]["edges"], graphs[j]["edges"]],
                    "isomorphic": m is not None,
                }
            )
    report = {
        "tolerance": args.tol,
        "candidates": [{k: v for k, v in g.items() if k != "adj"} for g in graphs],
        "pairs": pairs,
    }
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    for g in graphs:
        print(f"{g['path']}: edges {g['edges']} {g['kinds']}")
    for p in pairs:
        print(f"{p['a']} vs {p['b']}: isomorphic={p['isomorphic']}")


if __name__ == "__main__":
    main()
