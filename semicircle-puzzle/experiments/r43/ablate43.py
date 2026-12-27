"""Disentangle a change of residual center from the selected contact screens."""

import time
from collections import Counter

import numpy as np
from batch41 import CPP, complete
from bias43 import CONTACTS, FILES, HERE, model, settings
from pilot41 import OUT, RUNS, input_bank, write_report
from scan43 import manifest

DEST = RUNS / "r43a_ablation"


def main():
    bank = input_bank(0)
    order = OUT / "tasks0.npy"
    manifest(
        DEST,
        "Matched replay with individual contact masks",
        "On the same tasks, the two failed rows explain the loss of whole completions.",
        88,
        [*FILES, CPP, HERE / "ablate43.py", bank, order],
        seed_pair=[4301, 4302],
    )
    start, cpu = time.perf_counter(), time.process_time()
    positions = np.unique(np.r_[np.arange(768), 985, 1023, 1169, 1570, 4439, 6762, 9237])
    ids = np.load(order)[positions]
    pool = np.load(bank)[ids // 6].copy()
    pool[:, 10] = ids % 6
    idx = np.lexsort((pool[:, 10], ids // 6, pool[:, 0]))
    records = []
    for seed in CONTACTS:
        cfg = settings(seed)
        g = model(cfg)(0, cfg["spread"], cfg["trust"])
        for tag, enlarged in [
            ("baseline", []),
            ("one", CONTACTS[4301]),
            ("two", CONTACTS[4302]),
            ("three", CONTACTS[4301] + CONTACTS[4302]),
            ("all", None),
        ]:
            if time.process_time() - cpu > 80:
                break
            g.last = None
            g.pad[:] = cfg["pad"] if enlarged is not None else 0.018
            g.pad[g.fixed_pairs] = 0.00035
            for pair in enlarged or []:
                g.pad[g.model.edges.tolist().index(list(pair))] = 0.018
            counts = Counter()
            stats, trials = complete(g, pool[idx], cfg)
            for i, _ in trials:
                counts[int(positions[idx[i]])] += 1
            records.append(
                {
                    "seed": seed,
                    "enlarged": tag,
                    "tasks": len(pool),
                    "nodes": int(stats[:, 0].sum()),
                    "caps": int(sum(stats[:, 0] >= cfg["limit"])),
                    "leaves": len(trials),
                    "per_priority": counts,
                }
            )
            print(records[-1], flush=True)
    write_report(
        DEST / "result.json",
        {
            "records": records,
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.perf_counter() - start,
        },
    )


if __name__ == "__main__":
    main()
