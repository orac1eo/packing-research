"""Reprice the rotating cover and separate previously excluded assignments."""

import argparse
import time

import numpy as np
from domains43 import COORDS, HERE, polytope
from paired import FIXED, rotations
from pilot41 import RUNS, SUPPORT, Shell, input_bank, sha256_file, write_report
from priority41 import scores
from scan43 import LIMIT, PAD, manifest


def contains(bank: np.ndarray, data: np.ndarray) -> np.ndarray:
    """Match all ten integers of the key without a floating tolerance."""

    def keys(a):
        return np.ascontiguousarray(a[:, :10], dtype=np.int32).view("V40").ravel()

    return np.isin(keys(data), keys(bank))


def price(g, raw, data):
    """Test the original projected polytope, including its nonzero contact pad."""
    if len(data) > 6000:
        chunks = [price(g, raw, b) for b in np.array_split(data, (len(data) + 5999) // 6000)]
        return tuple(np.concatenate(a) for a in zip(*chunks, strict=True))
    angle = data[:, 0].astype(float)
    rotation = rotations(angle)
    baseline = raw[:8].reshape(4, 2) @ rotation
    t = (angle + raw[8] + np.pi * 1e6) % (2 * np.pi * 1e6) - np.pi * 1e6
    x = data[:, 1:9].reshape(-1, 4, 2) - baseline
    h = data[:, 9] - t
    distance = np.column_stack((x.reshape(-1, 8), h))
    offset = abs(data[:, 1:10] - np.rint(data[:, 1:10] - distance)).max(axis=1)
    v = np.column_stack(((x @ rotation.transpose(0, 2, 1)).reshape(-1, 8), h))
    rows = g.fixed_pairs + FIXED
    slack = g.b[rows] - v @ g.a[np.ix_(rows, COORDS[:9])].T
    slack[:, :6] += PAD
    slack[:, 6:] += (SUPPORT - g.model.state.radius) * 1e6
    _, wall = g.translations(slack[:, 6:])
    score = slack[:, :6] @ g.w[g.fixed_pairs] + wall
    score[slack[:, :6].min(axis=1) < -1e-8] = np.inf
    return score, offset


def main(k):
    source = RUNS / f"r43c_scan{k}/projected.npy"
    out = RUNS / f"r43d_filter{k}"
    manifest(
        out,
        "Exact-key difference of two projected schedules",
        "New keys outside the five-by-five window carry non-negligible shell volume.",
        46,
        [
            source,
            HERE / "filter43.py",
            HERE / "domains43.py",
            HERE.parent / "r41/priority41.py",
            input_bank(k),
        ],
        branch=k,
    )
    wall, cpu = time.perf_counter(), time.process_time()
    g = Shell(k)
    raw, _ = polytope(g, LIMIT, PAD)
    bank = np.load(input_bank(k))
    data = np.load(source)
    p, off = price(g, raw, data)
    ok = p <= LIMIT + 1e-8
    old = contains(bank, data)
    p0, _ = price(g, raw, bank)
    lost = (p0 <= LIMIT + 1e-8) & ~contains(data, bank)
    order = np.argsort(p, kind="stable")
    fresh = order[ok[order] & ~old[order]]
    r = {
        "projected": len(data),
        "passed": int(ok.sum()),
        "covered": int((ok & old).sum()),
        "old_in_range": int((p0 <= LIMIT + 1e-8).sum()),
        "missed_old": int(lost.sum()),
        "new": len(fresh),
        "beyond_two": int((off[fresh] > 2).sum()),
        "offset_counts": np.bincount(off[fresh].astype(int)).tolist(),
        "first_new": int(np.flatnonzero(~old[order])[0] + 1),
        "first_outside": int(np.flatnonzero(off[order] > 2)[0] + 1),
        "first_prices": p[fresh[:4]].tolist(),
    }
    print(r, flush=True)
    write_report(out / "counts.json", r)
    # Use the legacy phase model on the new keys with the lowest core cost.
    sample = fresh[:82000]
    pool = data[sample]
    volume, merit = scores(g, k, pool)
    rank = np.argsort(-merit.ravel(), kind="stable")
    rows = np.column_stack([pool, off[sample], np.zeros(len(pool))]).astype(np.int32)
    rows_path = out / "rows.npy"
    rank_path = out / "rank.npy"
    np.save(rows_path, rows)
    np.save(rank_path, rank.astype(np.int32))
    r.update(
        volume=float(np.exp(volume).sum()),
        phase_mass=float(np.exp(merit).sum()),
        rank_size=len(rank),
        rank_sha256=sha256_file(rank_path),
        rows_sha256=sha256_file(rows_path),
        top_offsets=np.bincount(rows[rank[:10000] // 6, 10]).tolist(),
        cpu_s=time.process_time() - cpu,
        wall_s=time.perf_counter() - wall,
    )
    write_report(out / "result.json", r)
    print(r, flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("branch", type=int, choices=[0, 1])
    main(ap.parse_args().branch)
