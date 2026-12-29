"""Exchange connected donor groups and compare exact rigid motion with free relaxation."""

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
from r7_strict import constraints
from r45a.align45 import PAIRS, RUNS, aligned, apply, contacts, manifest, moments, save, wrap
from r45a.exchange45 import RADIUS, cut_loss, exchange, fingerprint, layout
from r45a.polish45 import POLISH
from r46a.refit46 import CHECK

from semipack.fast import soft_relax_c
from semipack.io import read_candidate
from semipack.model import pack, unpack

HERE = Path("experiments/r47c")
SEEDS = (4721, 4722)
PILOTS = [RUNS / f"r47c_s{s}" for s in SEEDS]
FILES = [
    RUNS / "r36a_strict/a.json",
    RUNS / "r36a_strict/b.json",
    POLISH / "survivors.json",
    CHECK / "survivors.json",
]
MODES = ("free", "rigid")
SCHEDULE = (12.0, 140.0, 1600.0)
STEPS = 15
WALL = 420


def sources() -> dict:
    refs = {
        label: np.array([[p[k] for k in ("x", "y", "theta")] for p in read_candidate(path)])
        for label, path in zip("ab", FILES[:2], strict=True)
    }
    for label, graph, file in zip(
        "hk", ("d0d578136aa66712c080", "2bbd2a5250206c1e799d"), FILES[2:], strict=True
    ):
        fits = json.loads(file.read_text())["fits"]
        best = min((r for r in fits if r["signature"][0] == graph), key=lambda r: r["radius"])
        z = np.array(best["placements"])
        z[:, :2] -= np.array(best["center"])
        refs[label] = z
    return refs


def indices(mask: int) -> np.ndarray:
    return np.flatnonzero(mask >> np.arange(15) & 1)


def groups(z: np.ndarray) -> list[np.ndarray]:
    """Grow connected groups on the donor graph, with distinct label masks."""
    pair = contacts(z)[:105]
    neighbors = [0] * 15
    for i, j in zip(PAIRS.i[pair], PAIRS.j[pair], strict=True):
        neighbors[i] |= 1 << int(j)
        neighbors[j] |= 1 << int(i)
    prev = {1 << i for i in range(15)}
    levels = []
    for _ in range(2, 9):
        result = set()
        for mask in prev:
            more = 0
            for i in range(15):
                if mask >> i & 1:
                    more |= neighbors[i]
            more &= ~mask
            while more:
                result.add(mask | (more & -more))
                more &= more - 1
        levels.append(np.array(sorted(result), dtype=np.int32))
        prev = result
    return levels


def jacobian(p: np.ndarray, ids: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """A common translation and a rotation about the group mean replace the individual velocities."""
    other = np.setdiff1d(np.arange(15), ids)
    cols = np.r_[other, other + 15, other + 30]
    a = np.zeros((45, len(cols) + 3))
    a[cols, np.arange(len(cols))] = 1.0
    center = p[ids].mean(axis=0)
    d = p[ids] - center
    a[ids, -3] = 1
    a[ids + 15, -2] = 1
    a[ids, -1] = -d[:, 1]
    a[ids + 15, -1] = d[:, 0]
    a[ids + 30, -1] = 1
    return a, cols, center


def rotate(p: np.ndarray, phi: float) -> np.ndarray:
    c, s = np.cos(phi), np.sin(phi)
    return p @ np.array([[c, s], [-s, c]])


def move(x: np.ndarray, ids: np.ndarray, center: np.ndarray, offset: np.ndarray, angle: float):
    p, t, r = unpack(x)
    t = t.copy()
    p[ids] = center + offset + rotate(p[ids] - center, angle)
    t[ids] += angle
    return pack(p, t, r)


def project(z: np.ndarray, ids: np.ndarray, rigid: bool) -> tuple[np.ndarray, float]:
    x = pack(z[:, :2], wrap(z[:, 2]), RADIUS)
    reg = np.eye(45 - 3 * (len(ids) - 1) if rigid else 45)
    for k in range(STEPS):
        gaps, jac = constraints(x, 0.0)
        active = gaps < 0.0
        a = jac[active, :-1]
        if rigid:
            trans, cols, center = jacobian(unpack(x)[0], ids)
            a = a @ trans
        damping = 0.035 if k < 6 else 0.005
        dx = np.linalg.solve(a.T @ a + damping * reg, -a.T @ gaps[active])
        dx *= min(0.84, 0.35 / max(1e-9, abs(dx).max()))
        if rigid:
            x[cols] += dx[:-3]
            x = move(x, ids, center, dx[-3:-1], float(dx[-1]))
        else:
            x[:-1] += dx
    return x, float(np.sum(np.minimum(constraints(x, 0.0)[0], 0) ** 2))


def make_bank(seed: int, refs: dict, rng: np.random.Generator) -> tuple[list, dict, list]:
    hosts, donors = ("ab", "hk") if seed == 4721 else ("hk", "ab")
    pool, poses, bank = [], {}, []
    for donor in donors:
        levels = groups(refs[donor])
        for host in hosts:
            a = refs[host]
            for rec in aligned(a, refs[donor]):
                if rec["shared_pairs"] < 22:
                    continue
                perm = rec["perm"]
                b = apply(refs[donor], rec["sign"], rec["angle"], perm)
                index = len(bank)
                bank.append({**rec, "host": host, "donor": donor})
                poses[index] = (a, b)
                delta = abs(moments(a)[0] - moments(b)[0])
                for group in levels:
                    selected = rng.choice(group, min(len(group), 96), replace=False)
                    mapped = ((selected[:, None] >> np.array(perm)) & 1) @ (1 << np.arange(15))
                    loss = cut_loss(a, b, mapped)
                    drift = ((mapped[:, None] >> np.arange(15)) & 1) @ delta
                    eligible = np.flatnonzero(drift > 0.45)
                    eligible = eligible[np.argsort(loss[eligible])]
                    for rank in (0, 1, 2, 5, 10):
                        if rank < len(eligible):
                            j = eligible[rank]
                            pool.append((index, int(mapped[j]), float(loss[j])))
    return pool, poses, bank


def trials(pool: list, rng: np.random.Generator):
    epoch = 0
    while pool:
        rng.shuffle(pool)
        for idx, mask, loss in pool:
            angle = 0.0
            if epoch or rng.random() < 0.4:
                angle = float(rng.choice([-1, 1]) * rng.choice([0.16, 0.42, 0.9, 1.57, np.pi]))
            yield idx, mask, loss, angle
        epoch += 1


def summarize(stats: list) -> dict:
    v = np.array(stats)
    result = {}
    for j, mode in enumerate(MODES):
        r, d, e = v[:, j].T
        q = r[d > 0.08]
        result[mode] = {
            "median_projection_loss": float(np.median(e)),
            "median_proxy": float(np.median(r)),
            "far": len(q),
            "best_far_proxy": float(q.min()) if len(q) else None,
        }
    result["rigid_lower_proxy"] = int((v[:, 1, 0] < v[:, 0, 0]).sum())
    return result


def run(seed: int, out: Path, limit: int | None) -> None:
    manifest(
        out,
        "Connected donor exchanges and exact rigid group projection versus free projection",
        "Temporary rigid motion gives a distinct topology within 0.0005 of the best numerical radius.",
        seed,
        [
            *FILES,
            HERE / "groups47.py",
            Path("experiments/r45a/exchange45.py"),
            Path("experiments/r7_strict.py"),
        ],
        budget_s=WALL,
        sizes=list(range(2, 9)),
        modes=MODES,
        steps=STEPS,
        schedule=SCHEDULE,
        penalty_iterations=103,
        limit=limit,
    )
    wall, cpu = time.monotonic(), time.process_time()
    sys.stdout = (out / "stdout.log").open("x", buffering=1)
    sys.stderr = (out / "stderr.log").open("x", buffering=1)
    refs = sources()
    features = np.array([fingerprint(q) for q in refs.values()])
    rng = np.random.default_rng(seed)
    pool, poses, bank = make_bank(seed, refs, rng)
    save(out / "alignments.json", {"fits": bank, "pool": len(pool)})
    print("pool", len(pool), len(bank), time.monotonic() - wall)
    states, stats = [], []
    with (out / "history.tsv").open("x") as log:
        print(
            "trial fit mask size loss angle mode projected proxy distance nearest nfev".replace(
                " ", "\t"
            ),
            file=log,
        )
        for i, (idx, mask, loss, angle) in enumerate(trials(pool, rng)):
            if i == limit or time.monotonic() - wall > WALL - 6:
                break
            ids = indices(mask)
            z = exchange(*poses[idx], mask)
            if angle:
                center = moments(z[ids])[0].mean()
                x = move(
                    pack(z[:, :2], z[:, 2], RADIUS),
                    ids,
                    np.array([center.real, center.imag]),
                    np.zeros(2),
                    angle,
                )
                z = layout(x)
            pair, stat = [], []
            for mode in MODES:
                x, e = project(z, ids, mode == "rigid")
                x, nf = soft_relax_c(x, SCHEDULE, 103, 0.0)
                ds = abs(features - fingerprint(layout(x))).max(axis=1)
                d = float(ds.min())
                print(
                    i,
                    idx,
                    mask,
                    len(ids),
                    loss,
                    angle,
                    mode,
                    e,
                    x[-1],
                    d,
                    list(refs)[ds.argmin()],
                    nf,
                    sep="\t",
                    file=log,
                )
                pair.append(x)
                stat.append((x[-1], d, e))
            states.append(pair)
            stats.append(stat)
            if len(stats) % 128 == 0:
                print(len(stats), time.monotonic() - wall, summarize(stats))
                log.flush()
                np.save(out / "states.npy", np.array(states))
    np.save(out / "states.npy", np.array(states))
    result = {
        "pairs": len(states),
        "comparison": summarize(stats) if stats else {},
        "cpu_s": time.process_time() - cpu,
        "wall_s": time.monotonic() - wall,
    }
    save(out / "result.json", result)
    print(result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("seed", type=int, choices=SEEDS)
    parser.add_argument("--suffix", default="")
    parser.add_argument("--limit", type=int)
    args = parser.parse_args()
    run(args.seed, RUNS / f"r47c_s{args.seed}{args.suffix}", args.limit)
