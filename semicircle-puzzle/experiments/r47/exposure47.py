"""Measure exposure to proposed integer tasks under the round 41 volume model."""

import argparse
import json
import time
from pathlib import Path

import numpy as np
from _ledger import now_utc
from paired import RUNS, Paired, sha256_file, write_report
from pilot47 import HERE, band_files, band_schedule, config, schedules, visits
from priority41 import OUT as RANK
from priority41 import input_bank, tilt_inputs
from volume40 import tangent

RADIAL = RUNS / "r45b_pilot/visited.npy"


def files(k: int, completed: bool) -> dict[str, list[Path]]:
    first = 4101 + 3 * k
    pilots = {
        "narrow41": [RUNS / f"r41c_s{seed}/visited.npy" for seed in range(first, first + 3)],
        "previous": visits(k),
        "other": [
            RUNS / f"r{r}d_s{seed + k}/visited.npy"
            for r, seed in ((41, 4113), (42, 4211), (44, 4433))
        ],
    }
    if k == 0:
        pilots["other"].extend(RUNS / f"r43a_s{seed}/visited.npy" for seed in (4301, 4302))
    if completed:
        pilots["A"] = [RUNS / f"r47a_s{4701 + k}/visited.npy"]
        pilots["D"] = [RUNS / f"r47d_s{4731 + k}/visited.npy"]
    return pilots


def weights(k: int, bank: np.ndarray) -> np.ndarray:
    g = Paired(k)
    rows, inv, log_scale, _ = tangent(g, k)
    result = np.zeros((len(bank), 6))
    for i in range(0, len(bank), 3600):
        sample = bank[i : i + 3600]
        for j, (_, s) in enumerate(tilt_inputs(g, k, sample, rows, inv)):
            result[i : i + len(s), j] = np.exp(log_scale + 30 * np.log(np.maximum(1e-8, s)))
    baseline = json.loads((RANK / "result.json").read_bytes())["records"]
    expected = next(r["volume"] for r in baseline if r["branch"] == k)
    np.testing.assert_allclose(result.sum(axis=0), expected, rtol=1e-8)
    return result.ravel()


def record(k: int, completed: bool) -> dict:
    bank, rank = np.load(input_bank(k)), np.load(RANK / f"tasks{k}.npy")
    arrays = {
        key: np.unique(np.concatenate([np.load(p) for p in data]))
        for key, data in files(k, completed).items()
    }
    radial = np.load(RADIAL)
    arrays["other"] = np.union1d(arrays["other"], radial[radial[:, 0] == k, 1])
    bands = [np.load(path) for path in band_files(k)]
    first = band_schedule(rank, bands)
    second = schedules(rank, bank, config(4731 + k))
    if completed:
        assert np.isin(arrays["A"], first).all()
        assert np.isin(arrays["D"], second).all()
    else:
        arrays.update(A=first, D=second)
    assert not np.intersect1d(arrays["A"], arrays["D"]).size
    assert not np.intersect1d(arrays["D"], arrays["previous"]).size
    importance = weights(k, bank)
    total = importance.sum()
    pre = np.union1d(arrays["previous"], arrays["other"])
    all_pre = np.union1d(pre, arrays["narrow41"])
    joined = np.union1d(arrays["A"], arrays["D"])
    arrays.update(
        pre=pre,
        all_pre=all_pre,
        after=np.union1d(pre, joined),
        all_after=np.union1d(all_pre, joined),
        added=np.setdiff1d(joined, all_pre),
        narrow_hits=np.intersect1d(arrays["A"], bands[0]),
        broad_only=np.intersect1d(arrays["A"], np.setdiff1d(bands[1], bands[0])),
        later_tilt=arrays["A"][arrays["A"] % 6 != 0],
    )
    return {
        "branch": k,
        "total": float(total),
        "groups": {
            key: {"tasks": len(ids), "share": float(importance[ids].sum() / total)}
            for key, ids in arrays.items()
        },
    }


def main(completed: bool):
    start, cpu = time.monotonic(), time.process_time()
    out = RUNS / ("r47d_exposure" if completed else "r47a_design")
    out.mkdir()
    sources = [
        HERE / "pilot47.py",
        HERE / "exposure47.py",
        RADIAL,
        RANK / "result.json",
        HERE.parent / "r41/priority41.py",
        HERE.parent / "r40/volume40.py",
    ]
    for k in (0, 1):
        sources.extend([input_bank(k), RANK / f"tasks{k}.npy", *band_files(k)])
        sources.extend(p for group in files(k, completed).values() for p in group)
    write_report(
        out / "manifest.json",
        {
            "started": now_utc(),
            "budget_cpu_s": 60,
            "completed": completed,
            "method": "Task union and conditional shell volume at the leading radius",
            "hypothesis": "The two new schedules increase previous exposure without duplicate visits.",
            "inputs": {str(p): sha256_file(p) for p in sources},
        },
    )
    records = [record(k, completed) for k in (0, 1)]
    write_report(
        out / "result.json",
        {
            "records": records,
            "cpu_s": time.process_time() - cpu,
            "wall_s": time.monotonic() - start,
        },
    )
    for r in records:
        print(
            r["branch"], [(key, v["tasks"], round(v["share"], 6)) for key, v in r["groups"].items()]
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--completed", action="store_true")
    main(parser.parse_args().completed)
