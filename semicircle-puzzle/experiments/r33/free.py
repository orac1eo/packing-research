"""Search ranked orientations while releasing all fourteen relative centers."""

import argparse
import time
from collections import Counter
from pathlib import Path

import numpy as np
from _ledger import now_utc
from angles import PACKED
from conflicts import BASE, BEST, TARGET, read, write_report
from free26 import LIFT, THREAD_ENV, begin, checkpoint, verify
from geometric import check_angles
from pilot32 import LIMIT, Phase
from project import unimodular
from rank30 import ALTERNATE, BANK, OUT, Extension

from semipack.geometry import min_enclosing_circle
from semipack.io import sha256_file, write_candidate
from semipack.official import score_file

CONFIG = {
    3301: ((450, 110), 0.000065, 0.106),
    3302: ((450, 110), 0.000018, 0.106),
    3303: ((140, -70), 0.000018, 0.115),
    3304: ((790, -120), 0.000018, 0.115),
}
ORDER = OUT / "integer.npy"
SOURCES = [
    BASE,
    ORDER,
    BANK,
    ALTERNATE,
    PACKED,
    *(
        Path("experiments") / p
        for p in (
            "r33/free.py",
            "r32/pilot32.py",
            "r27/angles.py",
            "r26/free26.py",
            "r25/tilts.py",
            "r25/conflicts.py",
            "runs/r9b_angles/joint.json",
            "runs/r17d_modes/result.json",
        )
    ),
]


def angles():
    pool = np.concatenate([np.load(x, mmap_mode="r")[:, 0] for x in (BANK, ALTERNATE)])
    ranked = pool[np.load(ORDER, mmap_mode="r")[:, 0]].astype(int)
    _, idx = np.unique(ranked, return_index=True)
    ranked = ranked[np.sort(idx)]
    for start in range(0, len(ranked), 2000):
        yield from map(int, np.sort(ranked[start : start + 2000]))


class Free(Phase):
    """Body 1 fixes orientation and translation. Only the relative grid matters."""

    def __init__(self, shift, reg):
        reference = Extension(shift, 470, 0.0075, 890)
        super().__init__(reference.model.state.placements)
        self.reg = reg
        self.w = reference.w
        center = self.g.A[30:].reshape(-1, 15, 3)[:, :, :2].sum(axis=1)
        basis = np.linalg.qr(np.vstack([np.zeros((30, 2)), self.w[30:, None] * center]))[0]
        self.P = np.eye(41) - basis @ basis.T
        self.fit = np.vstack([(self.P * self.w) @ self.g.A, reg * np.eye(45)])
        self.previous = None
        self.angle = None

    def rotation(self, angle):
        if self.angle == angle:
            return self.factor
        p = self.g.p
        delta = angle * 1e-6 - p[1, 2]
        c, s = np.cos(delta), np.sin(delta)
        rotation = np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])
        raw = p.copy()
        raw[:, :2] = (p[:, :2] - p[1, :2]) @ rotation[:2, :2]
        raw[:, 2] = (p[:, 2] + delta + np.pi) % (2 * np.pi) - np.pi
        if abs(raw[:, 2]).max() > 3.140:
            return None
        raw *= 1e6
        M = (rotation @ LIFT.reshape(15, 3, 40)).reshape(45, 40)
        B = self.fit @ M
        if self.previous is None or abs(self.previous - angle) > 1400:
            self.U = unimodular(B)
            self.previous = angle
        Q, T = np.linalg.qr(B @ self.U)
        J = Q[:41] / self.w[:, None]
        wall = self.g.dual @ J[30:]
        self.angle = angle
        self.factor = (
            raw,
            rotation,
            M,
            self.U,
            Q,
            T,
            J,
            wall,
            np.maximum(1e-12, np.linalg.norm(wall, axis=1)),
        )
        return self.factor


def control(out):
    out.mkdir()
    write_report(
        out / "manifest.json",
        {
            "created_utc": now_utc(),
            "seed": "deterministic",
            "budget_cpu_s": 80,
            "settings": CONFIG,
            "hypothesis": "Recover relative centers without fixing the five-body core",
            "inputs": {str(f): sha256_file(f) for f in SOURCES},
        },
    )
    t, cpu = time.monotonic(), time.process_time()
    ideal = read(BASE)
    ideal[:, :2] -= ideal[1, :2].copy()
    a = round(ideal[1, 2] * 1e6)
    rows = []
    for seed, (shift, reg, radius) in CONFIG.items():
        g = Free(shift, reg)
        for tilt in (0, 1, -1):
            trials, n = g.extend(a, tilt, BEST + 1e-9, radius)
            row = {
                "seed": seed,
                "tilt": tilt,
                "nodes": n,
                "leaves": len(trials),
                "match": any(np.max(abs(q - ideal)) < 1e-10 for q in trials),
            }
            rows.append(row)
            print(row, flush=True)
    write_report(
        out / "result.json",
        {"cases": rows, "cpu_s": time.process_time() - cpu, "wall_s": time.monotonic() - t},
    )


def run(seed, out):
    shift, reg, radius = CONFIG[seed]
    cfg = {
        "seed": seed,
        "threads": THREAD_ENV,
        "budget_s": 150,
        "shift": shift,
        "reg": reg,
        "radius": radius,
        "limit": LIMIT,
        "target": TARGET,
    }
    begin(
        out,
        BASE,
        cfg,
        "Release all relative centers",
        "Ranked angles permit an alternative core",
        SOURCES,
    )
    t, cpu = time.monotonic(), time.process_time()
    g = Free(shift, reg)
    counts = Counter()
    best = BEST
    nearest = saved = None
    with (out / "grid.jsonl").open("w") as log:
        for a in angles():
            if time.monotonic() - t >= 147:
                break
            counts["orientations"] += 1
            for tilt in (0, 1, -1):
                trials, n = g.extend(a, tilt, TARGET, radius)
                counts.update(
                    nodes=n,
                    skipped=int(n == 0),
                    limited=int(n >= LIMIT or len(trials) >= 512),
                    leaves=len(trials),
                )
                for p in trials:
                    if abs(p[:, 2]).max() > np.pi:
                        counts["angle"] += 1
                        continue
                    q, area, repair = check_angles(p, g.g.pairs)
                    r = min_enclosing_circle(p[:, :2], p[:, 2])[2]
                    counts.update(area_pass=int(q is not None), below=int(r < TARGET))
                    row = {
                        "angle": a,
                        "tilt": tilt,
                        "repair": repair,
                        "radius": r,
                        "peak": float(area.max()),
                    }
                    if q is not None:
                        best = checkpoint(out, q, best, counts, log, row)
                    elif nearest is None or area.max() < nearest["peak"]:
                        nearest, saved = row, p
            if counts["orientations"] % 200 == 0:
                write_report(
                    out / "progress.json", {"counts": counts, "nearest": nearest, "best": best}
                )
        if saved is not None:
            path = out / "rejected.json"
            nearest["sha256"] = write_candidate(
                path, [dict(zip(("x", "y", "theta"), map(float, r), strict=True)) for r in saved]
            )
            verdict = score_file(path)
            nearest.update(valid=verdict.valid, errors=verdict.errors)
            if verdict.valid:
                best = checkpoint(out, saved, best, counts, log, nearest)
    report = {
        "counts": counts,
        "nearest": nearest,
        "best_official_radius": best,
        "source_official_radius": BEST,
        "search_wall_s": time.monotonic() - t,
        "search_cpu_s": time.process_time() - cpu,
    }
    write_report(out / "search.json", report)
    write_report(out / "result.json", verify(out, report))
    print(seed, counts, best)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("seed", type=int, choices=[0, *CONFIG])
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    if args.seed:
        run(args.seed, args.out)
    else:
        control(args.out)
