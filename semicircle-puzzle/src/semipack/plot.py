"""Figures: a packing with its enclosing circle and contact graph."""

from __future__ import annotations

import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, Wedge

from .geometry import PairTable, contact_features, min_enclosing_circle, pair_clearance
from .io import read_candidate


def draw_packing(
    path: str | Path,
    out: str | Path,
    title: str = "",
    contact_tol: float = 1e-3,
    label_shapes: bool = True,
) -> Path:
    """Render a candidate to `out` (format from the file suffix)."""
    placements = read_candidate(path)
    P = np.array([[float(p["x"]), float(p["y"])] for p in placements])
    TH = np.array([float(p["theta"]) for p in placements])
    n = len(P)
    pairs = PairTable.upper(n)
    cx, cy, radius = min_enclosing_circle(P, TH)
    sd = pair_clearance(P, TH, pairs)

    fig, ax = plt.subplots(figsize=(6.4, 6.4))
    cmap = plt.get_cmap("tab20")
    for i in range(n):
        colour = cmap(i % 20)
        ax.add_patch(
            Wedge(
                (P[i, 0], P[i, 1]),
                1.0,
                math.degrees(TH[i]) - 90.0,
                math.degrees(TH[i]) + 90.0,
                facecolor=colour,
                edgecolor="black",
                linewidth=0.8,
                alpha=0.55,
            )
        )
        if label_shapes:
            ax.text(
                P[i, 0] + 0.45 * math.cos(TH[i]),
                P[i, 1] + 0.45 * math.sin(TH[i]),
                str(i),
                ha="center",
                va="center",
                fontsize=8,
            )
    ax.add_patch(Circle((cx, cy), radius, fill=False, edgecolor="crimson", linewidth=1.4))

    contacts = contact_features(P, TH, pairs, tol=contact_tol)
    colour_of = {"arc-arc": "tab:blue", "arc-flat": "tab:green", "flat-arc": "tab:green", "flat-flat": "tab:purple"}
    for c in contacts:
        i, j = int(c["i"]), int(c["j"])
        ux, uy = c["normal"]  # type: ignore[misc]
        kind = f"{c['feature_i']}-{c['feature_j']}"
        if c["feature_i"] == "arc":
            pt_i = P[i] + np.array([ux, uy])
        else:
            pt_i = P[i] + np.array([-uy, ux]) * float(np.clip((P[j] - P[i]) @ np.array([-uy, ux]), -1.0, 1.0))
        if c["feature_j"] == "arc":
            pt_j = P[j] - np.array([ux, uy])
        else:
            pt_j = P[j] + np.array([-uy, ux]) * float(np.clip((P[i] - P[j]) @ np.array([-uy, ux]), -1.0, 1.0))
        ax.plot([pt_i[0], pt_j[0]], [pt_i[1], pt_j[1]], color=colour_of[kind], linewidth=1.2, zorder=5)
        if float(c["clearance"]) < 0.0:
            ax.plot([pt_i[0], pt_j[0]], [pt_i[1], pt_j[1]], color="red", linewidth=2.4, zorder=6)

    lim = radius + 0.25
    ax.set_xlim(cx - lim, cx + lim)
    ax.set_ylim(cy - lim, cy + lim)
    ax.set_aspect("equal")
    ax.set_xlabel("x (units of the semicircle radius)")
    ax.set_ylabel("y")
    ax.set_title(title or f"R = {radius:.9f}, min clearance {float(sd.min()):+.2e}")
    fig.tight_layout()
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=160)
    plt.close(fig)
    return out
