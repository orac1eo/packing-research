"""Sector recombination with transient body-dependent clearance margins."""

import hashlib
import json
import sys
import time
from datetime import UTC, datetime
from pathlib import Path

import numpy as np

from semipack.fast import soft_relax_c
from semipack.geometry import PairTable
from semipack.model import pack, unpack
from semipack.relax import al_polish, evaluate
from semipack.search import random_state

PAIRS = PairTable.upper(15)


def direction(t: np.ndarray) -> np.ndarray:
    return np.column_stack((np.cos(t), np.sin(t)))


def splice(a: np.ndarray, b: np.ndarray, count: int, angle: float) -> np.ndarray:
    """Replace one cap of parent A by a rotated cap of parent B, using centroids."""
    p, t, _ = unpack(a)
    q, u, _ = unpack(b)
    c, s = np.cos(angle), np.sin(angle)
    q = q @ np.array([[c, s], [-s, c]])
    u = u + angle
    i = np.argsort(p[:, 0] + 4 / (3 * np.pi) * np.cos(t))[-count:]
    j = np.argsort(q[:, 0] + 4 / (3 * np.pi) * np.cos(u))[-count:]
    t = t.copy()
    p[i], t[i] = q[j], u[j]
    return pack(p, t, 3.0)


def proposal(pool: list, rng: np.random.Generator) -> tuple[str, np.ndarray]:
    if len(pool) < 10 or rng.random() < 0.09:
        return "restart", random_state(rng)
    a = pool[int(len(pool) * rng.random() ** 2)][1]
    if rng.random() < 0.55:
        b = pool[rng.integers(len(pool))][1]
        return "splice", splice(a, b, rng.integers(4, 12), rng.uniform(-np.pi, np.pi))
    p, t, _ = unpack(a)
    centers = p + 0.45 * direction(t)
    idx = np.argsort(np.linalg.norm(centers, axis=1))[: rng.integers(4, 9)]
    z = rng.uniform(-np.pi, np.pi)
    c, s = np.cos(z), np.sin(z)
    centers[idx] = centers[idx] @ np.array([[c, s], [-s, c]])
    t = t.copy()
    t[idx] += z + rng.normal(0, 0.55, len(idx))
    return "twist", pack(centers - 0.45 * direction(t), t, 3.0)


def dump(path: Path, data: dict) -> str:
    path.write_text(json.dumps(data, indent=2) + "\n")
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(seed: int, out: Path, steps: int | None = None) -> None:
    start, cpu = time.monotonic(), time.process_time()
    out.mkdir()
    digest = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    dump(
        out / "manifest.json",
        {
            "timestamp_utc": datetime.now(UTC).isoformat(),
            "seed": seed,
            "threads": 1,
            "budget_s": 210,
            "steps": steps,
            "source": digest,
            "hypothesis": "Recombining caps and temporarily changing pair margins can yield competitive distinct contact graphs",
            "start": "random",
        },
    )
    rng = np.random.default_rng(seed)
    pool = []
    counts = {}
    n = 0
    with (out / "history.tsv").open("w") as log:
        print("trial move margin_scale proxy".replace(" ", "\t"), file=log)
        while time.monotonic() - start < 208 and (steps is None or n < steps):
            kind, x = proposal(pool, rng)
            scale = float(rng.choice([0.0, 0.03, 0.08, 0.15]))
            if scale:
                shifts = rng.uniform(-scale, scale, 15)
                x, _ = soft_relax_c(x, (1.0, 12.0), 65, shifts[PAIRS.i] + shifts[PAIRS.j])
            x, _ = soft_relax_c(x, (1.0, 10.0, 100.0, 1000.0), 105, 0.0)
            r = float(x[-1])
            n += 1
            counts[kind] = counts.get(kind, 0) + 1
            print(n, kind, scale, r, sep="\t", file=log)
            if len(pool) == 36 and r >= pool[-1][0]:
                continue
            p, t, _ = unpack(x)
            feat = np.sort(np.linalg.norm(p + 0.45 * direction(t), axis=1))
            match = next((i for i, v in enumerate(pool) if np.max(abs(v[2] - feat)) < 0.012), None)
            if match is not None:
                if pool[match][0] <= r:
                    continue
                pool.pop(match)
            pool.append((r, x, feat, n))
            pool.sort(key=lambda v: v[0])
            del pool[36:]
            if pool[0][3] == n:
                print(n, r, kind, flush=True)
                np.save(out / f"best_{n}.npy", x)
            if n < 10:
                continue
            if any(v[3] == n for v in pool[:12]):
                y, _ = al_polish(x, PAIRS, 1e-9, mu=1e4, outer=15, maxiter=350)
                ev = evaluate(y, PAIRS, 0.0)
                p, t, _ = unpack(y)
                dump(
                    out / f"layout_{n}.json",
                    {
                        "placements": np.column_stack((p, t)).tolist(),
                        "center": ev.center,
                        "radius": ev.radius,
                        "min_clearance": ev.min_clearance,
                        "trial": n,
                    },
                )
    layouts = {f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in out.glob("layout*.json")}
    dump(
        out / "result.json",
        {
            "wall_s": time.monotonic() - start,
            "cpu_s": time.process_time() - cpu,
            "trials": n,
            "moves": counts,
            "layouts": layouts,
            "elite_trials": [v[3] for v in pool],
        },
    )


if __name__ == "__main__":
    run(int(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else None)
