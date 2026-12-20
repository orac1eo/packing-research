"""Show what angular budgets see and what is lost by treating rings separately."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from fit import OUT, costs


def main():
    weights = np.loadtxt(OUT / "tangent_2833000_160.txt", skiprows=1)
    r, w = weights.T
    d, c, n = np.loadtxt("experiments/r13b/integral.txt").T / 1e8
    t = np.linspace(1e-5, 2.865, 12000)
    profiles = costs(d, np.arccos(c), t)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(9, 3.15), layout="constrained")
    ax.vlines(r / 1e6, 0, 100 * w / w.sum(), lw=1.4, color="#00756c")
    ax.set(xlim=(0, 2.865), xlabel="Circle radius", ylabel="Share of weight (%)")
    ax.set_title("A   Certificate at R = 2.833", loc="left", weight="bold", fontsize=11)
    bx.set_title("B   Incompatible profiles at R = 2.865", loc="left", weight="bold", fontsize=11)
    bx.stackplot(
        t,
        n[:2] @ profiles[:2],
        n[2:] @ profiles[2:],
        colors=["#328679", "#B7D3E7"],
        labels=["Ten outer pieces", "Five inner pieces"],
    )
    bx.axhline(1, color="#172E40", lw=1)
    for pos, label in [(1.882, "1.882"), (2.313, "2.313")]:
        bx.axvline(pos, ls="--", color="#8E3723", lw=1.25)
        bx.text(pos, 1.045, label, ha="center", fontsize=8, color="#8E3723")
    bx.set(
        xlim=(0, 2.865), ylim=(0, 1.15), xlabel="Circle radius", ylabel="Fraction of circumference"
    )
    bx.legend(loc="lower left", fontsize=8, framealpha=0.96)
    for panel in (ax, bx):
        panel.spines[["right", "top"]].set_visible(False)
        panel.tick_params(labelsize=8)
    fig.savefig(Path("paper/figures/round13_radial.pdf"), metadata={"CreationDate": None})
    fig.savefig(".cache/r13figure.png", dpi=115)


if __name__ == "__main__":
    main()
