"""Search a 40-dimensional lattice with all wall centers released."""

import argparse
import time
from collections import Counter
from pathlib import Path

import numpy as np
from conflicts import BASE, BEST, FRAMES, ROOT, TARGET, contact_system, read, source, write_report
from pilot import THREAD_ENV, begin, checkpoint, verify
from project import library, unimodular
from search import Reference

from semipack.caps import ContactPatches
from semipack.geometry import min_enclosing_circle
from semipack.io import sha256_file

CPP = Path("experiments/r26/wide.cpp")
D = 40
FREE = np.delete(np.arange(45), [3, 4, 5, 11, 26])
LIFT = np.eye(45)[:, FREE]
LIFT[11] = LIFT[2]
LIFT[26] = LIFT[29]


def enumerate_ball(T, z, G, bias, radius, limit):
    import ctypes

    variance = np.zeros_like(G.T)
    variance[1:] = np.cumsum(G.T[:-1] ** 2, axis=0)
    args = [T, z, G.T, variance, bias]
    for arr, shape in zip(args, [(D, D), (D,), (D, D), (D, D), (D,)], strict=True):
        if arr.shape != shape or not np.isfinite(arr).all():
            raise ValueError("Invalid branch input")
    out = np.empty((512, D))
    nodes = ctypes.c_int()
    n = library(CPP)(
        *[np.ascontiguousarray(a, dtype=float) for a in args],
        limit,
        len(out),
        radius,
        out,
        ctypes.byref(nodes),
    )
    return out[:n], nodes.value


class Released:
    def __init__(self, p, reg):
        self.g = contact_system(p)
        self.w = Reference((0, 0)).w
        center = np.zeros((41, 2))
        center[30:] = self.w[30:, None] * self.g.A[30:].reshape(-1, 15, 3)[:, :, :2].sum(axis=1)
        Q = np.linalg.qr(center)[0]
        self.P = np.eye(41) - Q @ Q.T
        self.fit = np.vstack([(self.P * self.w) @ self.g.A, reg * np.eye(45)])
        self.reg = reg
        self.last = None

    def search(self, angle, tilt, target, radius, limit, mean):
        p = self.g.p
        c, s = np.cos(angle * 1e-6), np.sin(angle * 1e-6)
        R = np.array([[c, s], [-s, c]])
        raw = p * 1e6
        raw[:, :2] = raw[:, :2] @ R
        raw[:, 2] += angle
        if abs(raw[:, 2]).max() > 3141500:
            return None, 0, 0
        base = np.rint(raw)
        base[3, 2] += tilt
        turn = np.eye(3)
        turn[:2, :2] = R
        x = ((base - raw) @ turn.T).ravel()
        M = np.kron(np.eye(15), turn) @ LIFT
        B = self.fit @ M
        if self.last is None or abs(angle - self.last) > 350:
            self.U = unimodular(B)
            self.last = angle
        U = self.U
        Q, T = np.linalg.qr(B @ U)
        rhs = self.g.b - self.g.A @ x
        rhs[30:] += (target - self.g.radius) * 1e6
        if tilt:
            from tilts import chords

            a, b = chords(self.g.p, 0, 3)
            rhs[0] = min(b - a @ x)
        goal = Q.T @ np.r_[self.P @ (self.w * rhs - mean), -self.reg * x]
        J = Q[:41] / self.w[:, None]
        bias = rhs - J @ goal
        wall = self.g.dual @ J[30:]
        slack = self.g.dual @ bias[30:]
        keep = np.argsort(slack / np.maximum(1e-12, np.linalg.norm(wall, axis=1)))[:10]
        room = np.r_[bias[:30] + 0.003, slack[keep] + 0.0002]
        G = np.vstack([J[:30], wall[keep]])
        h, n = enumerate_ball(T, goal, G, room, radius, limit)
        shifts = h @ U.T
        change = shifts @ M.T
        ok = ((rhs[30:] - change @ self.g.A[30:].T) @ self.g.dual.T).min(axis=1) >= -0.0002
        return (base.ravel() + shifts[ok] @ LIFT.T).reshape(-1, 15, 3) / 1e6, n, len(h)


def main(seed, out, control):
    j = FRAMES[seed - 2601]
    path = BASE if control else source(j)
    cfg = {
        "seed": seed,
        "threads": THREAD_ENV,
        "budget_s": 40 if control else 180,
        "frame": j,
        "input_sha256": sha256_file(path),
        "control": control,
        "limit": 180000,
        "reg": 0.00014,
        "radius": [0.082, 0.100, 0.116],
        "mean": 0.010,
    }
    files = [
        Path(__file__).resolve().relative_to(Path.cwd()),
        CPP,
        Path("experiments/r25/conflicts.py"),
        Path("experiments/r25/tilts.py"),
        Path("experiments/r17b/project.py"),
    ]
    begin(
        out,
        BASE,
        cfg,
        "Free support lattice",
        "Holding only a body pose and two tilt differences permits a better packing",
        files,
    )
    start, cpu = time.monotonic(), time.process_time()
    model = Released(read(path), cfg["reg"])
    counts = Counter()
    best = BEST
    recovered = False
    with (out / "grid.jsonl").open("w") as log:
        for i in range(300000):
            if time.monotonic() - start > cfg["budget_s"] - 2:
                break
            step = (i + 1) // 2 * (-1 if i % 2 else 1)
            angle = step // 3
            tilt = [0, -1, 1][step % 3]
            radius = cfg["radius"][(i // 6) % 3]
            q, n, h = model.search(
                angle, tilt, BEST + 1e-10 if control else TARGET, radius, cfg["limit"], cfg["mean"]
            )
            counts["visits"] += 1
            counts["nodes"] += n
            counts["limited"] += int(n >= cfg["limit"] or h >= 512)
            counts["leaves"] += h
            if q is None:
                counts["skipped"] += 1
                continue
            counts["wall_pass"] += len(q)
            for p in q:
                if np.array_equal(p, model.g.p):
                    recovered = True
                r = min_enclosing_circle(p[:, :2], p[:, 2])[2]
                if r > best + 1e-10:
                    continue
                counts["radius_pass"] += 1
                areas = ContactPatches(p, model.g.pairs, 1e-7).areas(p)
                if areas.max() <= 1e-6:
                    counts["area_pass"] += 1
                    if r < best - 1e-12:
                        best = checkpoint(out, p, best, counts, log, {"angle": angle, "tilt": tilt})
            if i % 100 == 0:
                write_report(out / "progress.json", dict(counts))
            if control and i >= 60:
                break
    search = {
        "counts": counts,
        "recovered": recovered,
        "source_official_radius": BEST,
        "best_official_radius": best,
        "search_cpu_s": time.process_time() - cpu,
        "search_wall_s": time.monotonic() - start,
    }
    write_report(out / "search.json", search)
    write_report(out / "result.json", verify(out, search))
    print(out, search)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("seed", type=int, choices=[2601, 2602, 2603])
    parser.add_argument("--control", action="store_true")
    parser.add_argument("--run-id")
    args = parser.parse_args()
    main(args.seed, ROOT / (args.run_id or f"r26c_s{args.seed}"), args.control)
