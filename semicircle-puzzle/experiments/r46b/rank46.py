"""Assess the extra information from the discrete third-wall arc at two bandwidths."""

import argparse
import json
import time
from pathlib import Path

import numpy as np
from arc46 import CENTER, CPP, EXTENT, OUT, sweep
from paired import RUNS, sha256_file, write_report
from partition46 import OUTPUT, Triangles, slack
from pilot41 import SUPPORT, Shell, input_bank
from support46 import CONTROL, FIX, FREE, HERE, SCALE, declare, support_rows

DEST = RUNS / "r46b_rank"
WIDE = 0.005
NARROW = 0.0002


def order(m):
    idx = np.flatnonzero(np.isin(m.rows, FIX).sum(axis=1) == 2)
    rows = []
    for tri in m.rows[idx]:
        first, last = tri[np.isin(tri, FIX)], tri[np.isin(tri, FREE)]
        rows.append(np.r_[first, last])
    return idx, np.array(rows)


def trials(m: Triangles, keys: np.ndarray, high: float, wide: float, thin: float):
    idx, rows = order(m)
    h, b = slack(m.g, keys, high)
    base = m.density(h, b)
    first = base @ m.factor[:, idx]
    total = base @ m.factor.sum(axis=1)
    # Gaussian approximation using just the two weak modes. Retain all actual hits.
    disp = m.transfer[rows[:, 2], 30:]
    scale = np.linalg.norm(disp, axis=1)
    s = (base[:, :10].max(axis=1)) ** (1 / 29)
    moments = np.zeros((len(keys), len(rows), 2))
    moments[:, :, 1] = np.sqrt(1 + s[:, None] / 60 * scale**2)
    p, origin = support_rows(m.g, keys)
    result = sweep(p, origin, rows, high * SCALE, wide, thin, moments)
    normal = np.column_stack((m.normals, np.ones(11)))
    weight = np.linalg.inv(normal[rows])[:, 2, 2]
    assert (weight > 0).all()
    extension = np.column_stack(
        [
            np.sum(first * result[:, :, j] * weight, axis=1) / width
            for j, width in ((2, wide), (4, thin))
        ]
    )
    counts = result[:, :, [1, 3]].sum(axis=1)
    return np.column_stack(
        [total, first.sum(axis=1), extension, counts, (result[:, :, 0] > 0).sum(axis=1)]
    ), (result[:, :, 1] > 0).sum(axis=0)


def summary(keys, data, visited, out, k):
    total, first, wide, thin, nw, nt, valid = data.T
    order0 = np.argsort(-total, kind="stable")
    result = {}
    for label, adjusted, successes in [("broad", wide, nw), ("narrow", thin, nt)]:
        hybrid = total - first + adjusted
        ids = np.argsort(-hybrid, kind="stable")
        n = min(10000, len(keys))
        ranks = np.argsort(ids)
        hits = ids[~np.isin(ids, visited)]
        path = out / f"{label}{k}.npy"
        np.save(path, (6 * hits[:25000]).astype(np.int32))
        result[label] = {
            "hits": int(successes.sum()),
            "eligible": int(sum(successes > 0)),
            "rescaled_over_predicted": float(adjusted.sum() / first.sum()),
            "replaced_top_10k": int(sum(~np.isin(ids[:n], order0[:n]))),
            "outside_previous_top_10k": int(sum(~np.isin(ids[:n], visited))),
            "outside_previous_reference_top_10k": int(sum(~np.isin(order0[:n], visited))),
            "new_rows": len(hits),
            "new_schedule_sha256": sha256_file(path),
            "best_new_rank": int(ranks[hits[0]] + 1) if len(hits) else None,
        }
    return dict(result, initial_screen_eligible=int(sum(valid > 0)))


def main(out: Path):
    files = [
        OUT / "result.json",
        CONTROL / "result.json",
        OUTPUT / "result.json",
        HERE / "rank46.py",
        HERE / "partition46.py",
        HERE / "arc46.py",
        CPP,
        HERE.parent / "r45b/marginal45.py",
    ]
    previous = [[RUNS / f"r45d_s{4531 + k + 2 * i}/visited.npy" for i in (0, 1)] for k in (0, 1)]
    for k in (0, 1):
        files.extend([input_bank(k), *previous[k]])
    declare(
        out,
        "Two fixed supports and an independently swept integer third center",
        "At least ten percent of the cores lack a two-fixed support in a 5e-9 band.",
        files,
        155,
        target=SUPPORT,
        width_steps=WIDE,
        narrow_steps=NARROW,
        extent_steps=EXTENT,
        center_bound_steps=CENTER,
        tilt=0,
        block_size=1024,
    )
    wall, cpu = time.monotonic(), time.process_time()
    arc_check = json.loads((OUT / "result.json").read_bytes())
    assert all(r["recovered"] for r in arc_check["records"])
    records = []
    for k in (0, 1):
        m = Triangles(Shell(k), k)
        bank = np.load(input_bank(k))
        bank[:, 10] = 0
        visited = np.concatenate([np.load(p) for p in previous[k]])
        seen = visited[visited % 6 == 0] // 6
        parts = []
        hist = np.zeros(20, dtype=int)
        for i in range(0, len(bank), 1024):
            if time.process_time() - cpu > 145:
                break
            raw, matched = trials(m, bank[i : i + 1024], SUPPORT, WIDE, NARROW)
            parts.append(raw)
            hist += matched
        if not parts:
            break
        data = np.vstack(parts)
        record = summary(bank[: len(data)], data, seen, out, k)
        record.update(
            branch=k, rows=len(data), broad_by_triple=hist.tolist(), triples=order(m)[1].tolist()
        )
        print(record, time.process_time() - cpu, flush=True)
        records.append(record)
        write_report(
            out / "result.json",
            {
                "records": records,
                "wall_s": time.monotonic() - wall,
                "cpu_s": time.process_time() - cpu,
            },
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=DEST)
    main(parser.parse_args().out)
