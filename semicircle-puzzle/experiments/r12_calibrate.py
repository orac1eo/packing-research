"""Compare remote rejections to geometric and quantization models on the round-9 controls."""

from __future__ import annotations

import json
import time
from pathlib import Path

from _ledger import SCORER_COMMIT, now_utc
from r5_area import THREAD_ENV, write_report

# isort: split
import numpy as np
import shapely

from semipack.io import read_candidate, sha256_file

ROOT = Path("experiments/runs")
SUB = Path("experiments/submissions")
FILES = {tag: ROOT / f"r9{tag}_angles/candidate.json" for tag in "abc"}


def read_rows(path: Path) -> np.ndarray:
    return np.array([[entry[k] for k in ("x", "y", "theta")] for entry in read_candidate(path)])


def model_inputs(rows):
    yield "pinned", rows
    for shift in (-np.pi, 0.0):
        transformed = rows.copy()
        transformed[:, 2] = np.round((rows[:, 2] - shift) % (2 * np.pi) + shift, 6)
        yield "signed_angles" if shift else "positive_angles", transformed
    for label, indices in [("pose", slice(None)), ("position", slice(2)), ("angle", 2)]:
        transformed = rows.copy()
        transformed[:, indices] = rows[:, indices].astype(np.float32)
        yield "float32_" + label, transformed
    for digits in [5, 6]:
        for func in (np.floor, np.trunc, np.ceil, np.rint):
            yield f"{func.__name__}_{digits}", func(rows * 10**digits) / 10**digits


def predict(rows, n=4096, rounds=None):
    theta = rows[:, 2, None] + np.linspace(-np.pi / 2, np.pi / 2, n)
    pts = rows[:, None, :2] + np.stack((np.cos(theta), np.sin(theta)), axis=2)
    if rounds is not None:
        pts = np.round(pts, rounds)
    polys = shapely.polygons(pts)
    i, j = np.triu_indices(15, 1)
    overlap = shapely.area(shapely.intersection(polys[i], polys[j])) > 1e-6
    return [[int(a), int(b)] for a, b in zip(i[overlap], j[overlap], strict=True)]


def main():
    out = ROOT / "r12a_calibration"
    out.mkdir()
    samples = {}
    for key, path in FILES.items():
        digest = sha256_file(path)
        receipt = json.loads(next(SUB.glob(f"*_{digest[:12]}.json")).read_text())
        assert receipt["candidate_sha256"] == digest
        samples[key] = {
            "path": str(path),
            "sha256": digest,
            "reported": receipt.get("reported_pairs", []),
        }
    write_report(
        out / "manifest.json",
        {
            "created_utc": now_utc(),
            "inputs": samples,
            "seed": "deterministic",
            "budget_s": 480,
            "scorer_commit": SCORER_COMMIT,
            "method": "paired diagnostic",
            "hypothesis": "Rotation, precision or tessellation reproduces the exact remote pair sets",
            "environment": THREAD_ENV,
            "source_sha256": sha256_file(__file__),
            "command": ".venv/bin/python experiments/r12_calibrate.py",
        },
    )
    wall, cpu = time.perf_counter(), time.process_time()
    result = {}
    for key, sample in samples.items():
        rows = read_rows(sample["path"])
        audit = json.loads((FILES[key].parent / "audit.json").read_text())
        rejected = sample["reported"]
        print(key, "remote", rejected)
        for pair in audit["pairs_below_1e-4"]:
            ij = [pair["i"], pair["j"]]
            if ij in rejected:
                print(
                    ij,
                    "polygon and dense (area x 1e6)",
                    *[round(pair[k] * 1e6, 7) for k in ("area_official_polygon", "area_inscribed")],
                    "angles",
                    rows[ij, 2],
                )
        models = {name: predict(trial) for name, trial in model_inputs(rows)}
        for n in (1024, 2048, 4097, 8192, 16384):
            models[f"vertices_{n}"] = predict(rows, n)
        for digits in (6, 7, 8, 9):
            models[f"vertices_rounded_{digits}"] = predict(rows, rounds=digits)
        models["dense"] = [
            [p["i"], p["j"]] for p in audit["pairs_below_1e-4"] if p.get("area_inscribed", 0) > 1e-6
        ]
        result[key] = models
    mismatch = {}
    for name in result["a"]:
        mismatch[name] = sum(
            len(set(map(tuple, result[k][name])) ^ set(map(tuple, samples[k]["reported"])))
            for k in samples
        )
    print(sorted(mismatch.items(), key=lambda p: p[1]))
    write_report(
        out / "result.json",
        {
            "predictions": result,
            "mismatched_pairs": mismatch,
            "wall_s": time.perf_counter() - wall,
            "cpu_s": time.process_time() - cpu,
        },
    )


if __name__ == "__main__":
    main()
