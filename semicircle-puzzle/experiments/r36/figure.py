"""Draw the two certified packings in the original round 12 labeling."""

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, Wedge
from verify36 import BOUND, ROOT, check


def main():
    fig, axes = plt.subplots(1, 2, figsize=(7, 3.62), layout="constrained")
    for key, ax in zip("ab", axes, strict=True):
        check(ROOT, key)
        rows = json.loads((ROOT / f"{key}.json").read_bytes())
        radius = float(BOUND)
        ax.add_patch(Circle((0, 0), radius, fill=False, lw=1.2, color="#152c41"))
        for i, row in enumerate(rows):
            theta = row["theta"]
            degrees = np.rad2deg(theta)
            center = np.array([row["x"], row["y"]])
            color = "#f0ad57" if i in (3, 6, 8) else "#b0d7e3"
            ax.add_patch(
                Wedge(
                    center,
                    1,
                    degrees - 90,
                    degrees + 90,
                    facecolor=color,
                    edgecolor="#17364d",
                    lw=0.75,
                )
            )
            x, y = center + 0.42 * np.array([np.cos(theta), np.sin(theta)])
            ax.text(
                x,
                y,
                str(i),
                bbox={"facecolor": color, "edgecolor": "none", "pad": 0.4},
                fontsize=8,
                ha="center",
                va="center",
                color="#0e273a",
            )
        axis = np.array([rows[6]["x"], rows[6]["y"]])
        axis *= radius / np.linalg.norm(axis)
        ax.plot(*np.stack([-axis, axis]).T, color="#9b3734", lw=1.15, ls=(0, (3, 3)))
        ax.set(xlim=(-3.02, 3.02), ylim=(-3.02, 3.02), aspect="equal")
        ax.set_title("A    Original branch" if key == "a" else "B    Reflected branch", fontsize=11)
        ax.axis("off")
    fig.savefig(Path("paper/figures/switch36.pdf"), metadata={"CreationDate": None})


if __name__ == "__main__":
    main()
