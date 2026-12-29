"""Cross signed-angle boundaries and check all six fixed pairs at the rescued keys."""

import argparse
from pathlib import Path

import numpy as np
from angle47 import HERE, MICRO, PROJECTED, begin, finish, true_areas
from batch41 import frames
from check47 import OUT
from paired import RUNS
from pilot41 import Shell, input_bank
from r5_area import exact_areas
from sweep47 import CPP, model, native, physical, scan

TURN = round(2 * np.pi * MICRO)


def crosses(g, bank):
    ids = np.flatnonzero(abs(bank[:, 9]) < 540)
    if not len(ids):
        return []
    x = model(g, bank[ids])
    same = scan(x)
    sign = np.sign(x[:, 6])
    x[:, 1] -= sign * TURN / MICRO
    x[:, 5] += sign * (2 * np.pi * MICRO - TURN)
    x[:, 6] -= sign * TURN
    result = np.zeros((len(ids), 10))
    native()(len(ids), np.ascontiguousarray(x), result)
    rows = []
    for j in np.flatnonzero(result[:, 5] != 999):
        p = physical(g, bank[ids[j]])
        shifts = [int(same[j, 6]), int(result[j, 5] - sign[j] * TURN)]
        areas = true_areas(p, shifts)
        rows.append({"index": int(ids[j]), "shifts": shifts, "areas": areas.tolist()})
    return rows


def main(out):
    bank = OUT / "rescued.npy"
    start = begin(
        out,
        "The opposite signed branch adds no core and the two repaired keys pass all six fixed contacts.",
        40,
        [
            *PROJECTED,
            bank,
            CPP,
            HERE / "sweep47.py",
            HERE / "cross47.py",
            input_bank(0),
            input_bank(1),
        ],
    )
    records = []
    for k in (0, 1):
        g = Shell(k)
        checks = []
        for key in np.load(bank):
            p = frames(g, key[:10][None])[0][0] / MICRO
            p[8, 2] = (round(p[8, 2] * MICRO) + key[10]) / MICRO
            ids = g.fixed_pairs
            areas = exact_areas(p, g.model.pairs)[ids] * MICRO
            checks.append(
                {"key": key.tolist(), "pairs": g.model.edges[ids].tolist(), "areas": areas.tolist()}
            )
        records.append(
            {
                "branch": k,
                "checks": checks,
                "crosses": [crosses(g, np.load(path)) for path in [PROJECTED[k], input_bank(k)]],
            }
        )
        print(records[-1], flush=True)
        finish(out, start, records=records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=RUNS / "r47b_cross")
    main(parser.parse_args().out)
