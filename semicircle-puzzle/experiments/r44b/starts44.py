"""Fresh wall fans versus disk starts, paired by mutation and cooling schedule."""

from __future__ import annotations

import argparse
import json
import math
import os
import platform
import time
from datetime import UTC, datetime
from pathlib import Path

import numpy as np
from scipy.spatial.distance import pdist

from semipack.fast import kernel_name, soft_relax_c
from semipack.io import sha256_file
from semipack.model import pack, unpack
from semipack.search import random_state

TAU = 2 * math.pi
CENTROID = 4 / (3 * math.pi)
RUNS = Path("experiments/runs")
SCHEDULE = (1.0, 10.0, 100.0, 1000.0)
PERIOD = 256
STARTS = 8
MAXITER = 88
MODES = ("fan", "random")


def write(path: Path, data: object) -> None:
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def direction(angle: np.ndarray) -> np.ndarray:
    return np.column_stack((np.cos(angle), np.sin(angle)))


def wall(a: np.ndarray, d: np.ndarray, radius: float) -> np.ndarray:
    """Return disk centers with centroid azimuth a and normal angle a+d."""
    ac = CENTROID * np.cos(d)
    arc = ac + np.sqrt((radius - 1) ** 2 - (CENTROID * np.sin(d)) ** 2)
    b = ac - np.abs(np.sin(d))
    end = b + np.sqrt(radius**2 - 1 - CENTROID**2 + b**2)
    r = np.where(arc * np.cos(d) >= CENTROID, arc, end)
    return r[:, None] * direction(a) - CENTROID * direction(a + d)


def fan(rng: np.random.Generator, slot: int) -> np.ndarray:
    """Stagger facing directions on a ring, with an independent random interior."""
    n = 10 + slot % 2
    a = TAU * (rng.random() + np.arange(n) / n) + rng.normal(0, 0.035, n)
    hand = rng.choice([-1, 1])
    if slot // 2 == 0:
        # Alternate oblique orientations, with opposite radial components.
        d = np.where(np.arange(n) % 2, 2.02, -1.14) * hand
    elif slot // 2 == 1:
        d = np.where(np.arange(n) % 2, 2.65, 0.54) * hand
    elif slot // 2 == 2:
        d = np.where(rng.random(n) < 0.45, 2.3, 1.1) * hand
    else:
        d = rng.uniform(-math.pi, math.pi, n)
    d += rng.normal(0, 0.23, n)
    p = wall(a, d, 2.95)
    m = 15 - n
    q = direction(TAU * rng.random(m)) * (1.42 * np.sqrt(rng.random((m, 1))))
    t = TAU * rng.random(m)
    return pack(np.vstack((p, q - CENTROID * direction(t))), np.r_[a + d, t], 3.2)


def mutate(rng: np.random.Generator, x: np.ndarray) -> np.ndarray:
    """Perturb random labels or spin a neighborhood about each body's centroid."""
    p, t, radius = unpack(x)
    t = t.copy()
    k = int(rng.integers(1, 4))
    idx = rng.choice(len(p), size=k, replace=False)
    if rng.random() < 0.76:
        p[idx] += rng.normal(0, 0.35, (k, 2))
        t[idx] += rng.normal(0, 0.8, k)
    else:
        c = p + CENTROID * direction(t)
        idx = np.argsort(np.linalg.norm(c - c[idx[0]], axis=1))[:k]
        t[idx] += rng.uniform(-math.pi, math.pi, k)
        p[idx] = c[idx] - CENTROID * direction(t[idx]) + rng.normal(0, 0.09, (k, 2))
    return pack(p, t, radius + 0.2)


def fingerprint(x: np.ndarray) -> np.ndarray:
    """Coarse diversity screen invariant to relabeling and rigid motions."""
    p, t, _ = unpack(x)
    return np.r_[np.sort(pdist(p)), np.sort(pdist(p + CENTROID * direction(t)))]


class Search:
    def __init__(self, mode: str, seed: int):
        self.mode = mode
        self.seed = seed
        self.current: np.ndarray | None = None
        self.pool: list[tuple[int, np.ndarray, np.ndarray]] = []
        self.evals = self.accepted = 0
        self.history: list[dict] = []
        self.cpu = 0.0

    def step(self, step: int) -> None:
        start = time.process_time()
        slot = step % PERIOD
        rng = np.random.default_rng([self.seed, step])
        if slot < STARTS:
            trial = fan(rng, slot) if self.mode == "fan" else random_state(rng)
        else:
            assert self.current is not None
            trial = mutate(rng, self.current)
        x, n = soft_relax_c(trial, SCHEDULE, MAXITER, 0.0)
        self.evals += n
        score = float(x[-1])  # soft radius only, never a competition score
        if slot == 0:
            self.current = x
            self.history.append({"block": step // PERIOD, "starts": [], "best": score})
        row = self.history[-1]
        if slot < STARTS:
            row["starts"].append(score)
        assert self.current is not None
        temp = 0.0045 - 0.002 * slot / PERIOD
        delta = score - self.current[-1]
        accept = slot >= STARTS and rng.exponential(temp) > delta
        if accept or delta < 0:
            self.current = x
        self.accepted += int(accept)
        row["best"] = min(row["best"], score)
        if len(self.pool) < 32 or score < self.pool[-1][1][-1]:
            key = fingerprint(x)
            match = next(
                (i for i, (_, _, z) in enumerate(self.pool) if np.max(np.abs(key - z)) < 0.05), None
            )
            if match is None or score < self.pool[match][1][-1]:
                if match is not None:
                    self.pool.pop(match)
                self.pool.append((step, x, key))
                self.pool.sort(key=lambda v: v[1][-1])
                del self.pool[32:]
        self.cpu += time.process_time() - start

    def save(self, out: Path, steps: int) -> None:
        write(
            out / f"{self.mode}.json",
            {
                "steps": steps,
                "evaluations": self.evals,
                "accepted_hops": self.accepted,
                "cpu_s": self.cpu,
                "blocks": self.history,
                "relaxed": [{"step": i, "state": x.tolist()} for i, x, _ in self.pool],
            },
        )


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("seed", type=int)
    ap.add_argument("--suffix", default="")
    ap.add_argument("--steps", type=int)
    args = ap.parse_args()
    out = RUNS / f"r44b_s{args.seed}{args.suffix}"
    out.mkdir()
    paths = [Path(__file__).relative_to(Path.cwd()), Path("src/semipack/_kernel.c")]
    paths.extend(sorted(Path("src/semipack").glob("*.py")))
    write(
        out / "manifest.json",
        {
            "started": datetime.now(UTC).isoformat(),
            "seed": args.seed,
            "hypothesis": "Wall fans outperform matched disk starts and access a third competitive graph.",
            "method": "Paired independent starts and block mutations with C penalty relaxation",
            "expected": "Lower soft block minima and a new polished graph within 0.0001 of the strict record.",
            "initial_candidate": None,
            "budget_s": 300,
            "steps_for_replay": args.steps,
            "period": PERIOD,
            "starts": STARTS,
            "schedule": SCHEDULE,
            "maxiter": MAXITER,
            "penalty_margin": 0,
            "processes": 1,
            "threads": 1,
            "hardware": platform.machine(),
            "logical_cpus": os.cpu_count(),
            "cpu": next(
                (
                    s.split(":", 1)[1].strip()
                    for s in Path("/proc/cpuinfo").read_text().splitlines()
                    if s.startswith("model name")
                ),
                None,
            ),
            "solver_sha256": sha256_file(paths[0]),
            "sources": {str(p): sha256_file(p) for p in paths},
            "scorer_commit": "78a78626f098cd236f3a09bb2cb242f72951599d",
            "kernel": kernel_name(),
            "python": platform.python_version(),
            "numpy": np.__version__,
        },
    )
    t, cpu = time.monotonic(), time.process_time()
    searches = [Search(mode, args.seed) for mode in MODES]
    step = 0
    with (out / "progress.log").open("x") as log:
        while time.monotonic() - t < 296 and (args.steps is None or step < args.steps):
            for arm in searches[:: 1 if step % 2 == 0 else -1]:
                arm.step(step)
            step += 1
            if step % PERIOD == 0:
                for arm in searches:
                    arm.save(out, step)
                print(
                    step,
                    time.monotonic() - t,
                    *(arm.pool[0][1][-1] for arm in searches),
                    file=log,
                    flush=True,
                )
    for arm in searches:
        arm.save(out, step)
    write(
        out / "result.json",
        {
            "steps_per_method": step,
            "wall_s": time.monotonic() - t,
            "cpu_s": time.process_time() - cpu,
            "modes": list(MODES),
        },
    )


if __name__ == "__main__":
    main()
