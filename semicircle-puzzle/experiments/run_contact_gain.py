#!/usr/bin/env python
"""Round-2 contact analysis: does the contact-type census explain the tolerance gain?

For every pooled state that the ranking screened, the strictly feasible radius
is measured with an augmented-Lagrangian polish; the gain is the difference to
the screened official-tolerance radius.  The script reports the rank
correlation between the gain and the number of arc contacts.  The screened
radius is the last round of a short polish, not a converged optimum, so the
correlation is a diagnostic and not a measurement of the true gain.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import numpy as np
from scipy.stats import spearmanr

from semipack.geometry import PairTable, min_enclosing_circle
from semipack.model import N_SHAPES, unpack
from semipack.relax import al_polish, recenter

RANKING = ROOT / "experiments" / "runs" / "r2_pool_rank" / "ranking.json"
OUT = ROOT / "experiments" / "runs" / "r2_contacts" / "gain_analysis.json"
MARGIN = 5e-6


def strict_radius(state: np.ndarray, pairs: PairTable) -> float:
    """Radius of the state polished to strict feasibility at the search margin."""
    x, _ = al_polish(state, pairs, MARGIN, mu=1e5, outer=30, maxiter=300, backend="c")
    P, TH, _ = unpack(recenter(x))
    return float(min_enclosing_circle(P, TH)[2])


def main() -> None:
    pairs = PairTable.upper(N_SHAPES)
    ranking = json.loads(RANKING.read_text(encoding="utf-8"))
    rows = []
    for entry in ranking:
        if entry.get("error") or "screened_radius" not in entry:
            continue
        state = np.array(json.loads((ROOT / str(entry["source"])).read_text(encoding="utf-8")))
        strict = strict_radius(state, pairs)
        kinds = entry["contacts"]
        rows.append(
            {
                "source": entry["source"],
                "strict_radius": strict,
                "screened_radius": float(entry["screened_radius"]),
                "gain": strict - float(entry["screened_radius"]),
                "arc_contacts": int(kinds.get("arc-arc", 0)) + int(kinds.get("arc-flat", 0)),
                "flat_flat": int(kinds.get("flat-flat", 0)),
                "contacts": kinds,
            }
        )
    gain = np.array([r["gain"] for r in rows])
    arc = np.array([r["arc_contacts"] for r in rows])
    flat = np.array([r["flat_flat"] for r in rows])
    report = {
        "members": len(rows),
        "gain_median": float(np.median(gain)) if len(gain) else None,
        "gain_min": float(gain.min()) if len(gain) else None,
        "gain_max": float(gain.max()) if len(gain) else None,
        "spearman_gain_vs_arc_contacts": float(spearmanr(gain, arc).statistic) if len(rows) > 2 else None,
        "spearman_gain_vs_flat_flat": float(spearmanr(gain, flat).statistic) if len(rows) > 2 else None,
        "distinct_censuses": sorted({json.dumps(r["contacts"], sort_keys=True) for r in rows}),
        "rows": rows,
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(
        json.dumps(
            {k: v for k, v in report.items() if k != "rows"},
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
