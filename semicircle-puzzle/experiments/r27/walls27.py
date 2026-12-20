"""Replay pre-screen leaves, measure all walls, and find a smallest empirical cover."""

from __future__ import annotations

import argparse
import json
import time
from collections import Counter
from functools import cache
from pathlib import Path
from unittest.mock import patch

import free26
import numpy as np
from _ledger import now_utc
from conflicts import FRAMES, ROOT, TARGET, State, read, source, walls, write_report
from free26 import LIFT, Released, enumerate_ball
from tilts import WALL

from semipack.caps import ContactPatches
from semipack.geometry import min_enclosing_circle
from semipack.io import sha256_file

PAD = 0.0002
LABELS = ["1+", "1-", *map(str, WALL[2:])]


def minimum_cover(edges: list[tuple[int, ...]]) -> tuple[int, ...] | None:
    """Return a shortest list of wall rows meeting every nonempty violation set."""
    groups = sorted(set(edges), key=lambda g: (len(g), g))
    if () in groups:
        return None
    masks = {j: sum(1 << i for i, g in enumerate(groups) if j in g) for j in set().union(*groups)}

    @cache
    def visit(missing: int) -> tuple[int, ...]:
        if not missing:
            return ()
        # Every cover must include some row of the first uncovered group.
        choices = groups[(missing & -missing).bit_length() - 1]
        return min(
            ((j, *visit(missing & ~masks[j])) for j in choices), key=lambda sol: (len(sol), sol)
        )

    return visit((1 << len(groups)) - 1)


def summary(cases: list[dict], triples: list[str]) -> dict:
    keys = [tuple(c["violated"]) for c in cases]
    cover = minimum_cover(keys)
    narrow = [c["gap_micro"] for c in cases]
    return {
        "count": len(cases),
        "distinct_conflicts": len(set(keys)),
        "min_gap_micro": min(narrow, default=None),
        "max_projection_error_micro": max(
            (abs(c["gap_micro"] - c["deficit_micro"]) for c in cases), default=None
        ),
        "worst_equals_support": sum(triples[c["worst"]] == c["supports"] for c in cases),
        "support_counts": dict(Counter(c["supports"] for c in cases)),
        "cover": None if cover is None else [triples[i] for i in cover],
        "violation_counts": dict(Counter(triples[i] for row in keys for i in row)),
    }


def annotate(
    m: Released, angle: int, tilt: int, h: np.ndarray, goal: np.ndarray, selected_rows: np.ndarray
) -> list[dict]:
    c, s = np.cos(angle * 1e-6), np.sin(angle * 1e-6)
    turn = np.array([[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]])
    raw = (m.g.p * 1e6) @ turn
    raw[:, 2] += angle
    base = np.rint(raw)
    base[3, 2] += tilt
    M = np.kron(np.eye(15), turn) @ LIFT
    q, _ = np.linalg.qr((m.fit @ M) @ m.U)
    J = q[30:41] / m.w[30:, None]
    W = m.g.dual @ J
    A = m.g.A[30:]
    b = m.g.b[30:] + (TARGET - m.g.radius) * 1e6
    x = ((base - raw) @ turn.T).ravel()
    slack = m.g.dual @ (b - A @ x - J @ goal)
    keep = np.argsort(slack / np.maximum(1e-12, np.linalg.norm(W, axis=1)))[:10]
    assert np.allclose(W[keep], selected_rows, atol=1e-10)
    rows = []
    for shift in h @ m.U.T:
        p = (base.ravel() + shift @ LIFT.T).reshape(15, 3) / 1e6
        slack = m.g.dual @ (b - A @ (x + M @ shift))
        assert slack[keep].min() >= -PAD - 1e-9
        cx, cy, r = min_enclosing_circle(p[:, :2], p[:, 2])
        rho, wall = walls(State(p, np.array([cx, cy]), r))
        assert (
            tuple(wall[:, :45].reshape(11, 15, 3)[:, :, :2].sum(axis=2).astype(bool).argmax(axis=1))
            == WALL
        )
        active = ",".join(LABELS[i] for i in np.flatnonzero(abs(rho - r) < 1e-10))
        areas = ContactPatches(p, m.g.pairs, 1e-7).areas(p)
        rows.append(
            {
                "angle": angle,
                "tilt": tilt,
                "area": float(areas.max()),
                "radius": float(r),
                "supports": active,
                "gap_micro": float((r - TARGET) * 1e6),
                "worst": int(slack.argmin()),
                "deficit_micro": float(-slack.min()),
                "min_selected_slack_micro": float(slack[keep].min()),
                "selected": keep.tolist(),
                "violated": np.flatnonzero(slack < -PAD).tolist(),
            }
        )
    return rows


def replay(frame: int, visits: int, prefix: dict, deadline: float) -> dict:
    m = Released(read(source(frame)), 0.00014)
    triples = [",".join(LABELS[t] for t in np.flatnonzero(z)) for z in m.g.dual]
    records = []
    counts = Counter()
    by_sign = {}

    def observe(T, z, G, bias, radius, limit):
        hits, n = enumerate_ball(T, z, G, bias, radius, limit)
        if len(hits):
            records.extend(annotate(m, angle, tilt, hits, z, G[30:]))
        return hits, n

    with patch.object(free26, "enumerate_ball", observe):
        for i in range(visits):
            if time.process_time() > deadline:
                break
            step = (i + 1) // 2 * (-1 if i % 2 else 1)
            angle = step // 3
            tilt = [0, -1, 1][step % 3]
            sign = angle < 0
            m.last, m.U = by_sign.get(sign, (None, None))
            q, n, h = m.search(
                angle, tilt, TARGET, [0.082, 0.100, 0.116][(i // 6) % 3], 180000, 0.010
            )
            by_sign[sign] = (m.last, m.U)
            counts.update(visits=1, leaves=h, nodes=n, wall_pass=len(q) if q is not None else 0)
            if i + 1 == prefix["counts"]["visits"]:
                original = sorted(
                    (z["angle"], z["tilt"], round(z["radius"], 12), round(z["area"], 14))
                    for z in prefix["cases"]
                )
                replayed = sorted(
                    (z["angle"], z["tilt"], round(z["radius"], 12), round(z["area"], 14))
                    for z in records
                )
                assert original == replayed
                counts["matched_prefix"] = len(replayed)
    assert len(records) == counts["leaves"]
    return {
        "frame": frame,
        "counts": counts,
        "triples": triples,
        "all": summary(records, triples),
        "passing": summary([row for row in records if row["area"] <= 1e-6], triples),
        "cases": records,
    }


def main(out: Path):
    start, cpu = time.monotonic(), time.process_time()
    out.mkdir()
    prefixes = [ROOT / f"r26c_review_{j}/result.json" for j in FRAMES]
    pilots = [ROOT / f"r26c_s{seed}/search.json" for seed in (2601, 2602, 2603)]
    files = [
        Path("experiments/r27/walls27.py"),
        Path("experiments/r26/free26.py"),
        free26.CPP,
        *map(source, FRAMES),
        *prefixes,
        *pilots,
    ]
    write_report(
        out / "manifest.json",
        {
            "created_utc": now_utc(),
            "seed": "deterministic",
            "hypothesis": "A small set of omitted wall triples rejects the area-passing leaves.",
            "budget_cpu_s": 150,
            "threads": 1,
            "per_frame_cpu_s": 43,
            "target": TARGET,
            "revision": "e9a3b44",
            "pad_micro": PAD,
            "files": {str(f): sha256_file(f) for f in files},
        },
    )
    frames = []
    for frame, prefix, pilot in zip(FRAMES, prefixes, pilots, strict=True):
        data = replay(
            frame,
            json.loads(pilot.read_bytes())["counts"]["visits"],
            json.loads(prefix.read_bytes()),
            time.process_time() + 43,
        )
        write_report(out / f"frame_{frame}.json", data)
        print(frame, data["counts"], data["passing"], flush=True)
        frames.append(data)
    assert all(r["triples"] == frames[0]["triples"] for r in frames)
    triples = frames[0]["triples"]
    all_rows = [c for r in frames for c in r["cases"]]
    prefix_rows = [c for r in frames for c in r["cases"][: r["counts"]["matched_prefix"]]]
    report = {
        "counts": [r["counts"] for r in frames],
        "all": summary(all_rows, triples),
        "passing": summary([r for r in all_rows if r["area"] <= 1e-6], triples),
        "prefix_passing": summary([r for r in prefix_rows if r["area"] <= 1e-6], triples),
    }
    report.update(cpu_s=time.process_time() - cpu, wall_s=time.monotonic() - start)
    write_report(out / "result.json", report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    main(parser.parse_args().out)
