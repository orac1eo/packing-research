"""Build the paper figures from run artifacts and final candidates."""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from semipack.audit import audit_file
from semipack.plot import draw_packing

FIG = ROOT / "paper" / "figures"
LOG_LINE = re.compile(r"step\s+(\d+)\s+proxy\s+([0-9.]+)\s+official\s+([0-9.]+).*t\s+([0-9.]+)s")


def convergence(runs: list[str], out: Path) -> None:
    """Best officially valid radius against wall time for each pilot run."""
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    styles = {
        "default": ("tab:blue", "-"),
        "kickonly": ("tab:green", "-"),
        "stiff": ("tab:orange", "--"),
        "confirm": ("tab:purple", "-."),
    }
    for run in runs:
        arm = next(k for k in styles if k in run)
        ts, rs = [0.0], []
        for line in (ROOT / "experiments" / "runs" / run / "run.log").read_text().splitlines():
            m = LOG_LINE.search(line)
            if m:
                ts.append(float(m.group(4)))
                rs.append(float(m.group(3)))
        rs = [rs[0]] + rs if rs else []
        if len(ts) == len(rs) and rs:
            ax.step(ts, rs, where="post", color=styles[arm][0], linestyle=styles[arm][1], linewidth=1.2, alpha=0.85)
            ax.plot([], [], color=styles[arm][0], linestyle=styles[arm][1], label=run)
    ax.axhline(2.948526950912552, color="crimson", linewidth=1.0, linestyle=":")
    ax.text(4, 2.9490, "public witness 2.948527", color="crimson", fontsize=8)
    ax.set_xlabel("wall time (s)")
    ax.set_ylabel("best officially valid radius")
    ax.set_ylim(2.948, 3.02)
    ax.legend(fontsize=7, loc="upper right")
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)


def overlap_areas(audits: dict[str, str], out: Path) -> None:
    """Official polygon intersection areas of every overlapping pair."""
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    for name, path in audits.items():
        rep = json.loads(Path(path).read_text())
        areas = [r["area_official_polygon"] for r in rep["pairs_below_1e-4"] if "area_official_polygon" in r]
        if areas:
            ax.hist([a * 1e6 for a in areas], bins=20, alpha=0.6, label=f"{name} ({len(areas)} pairs)")
    ax.axvline(1.0, color="crimson", linewidth=1.2)
    ax.set_xlabel("official polygon intersection area (1e-6 units)")
    ax.set_ylabel("number of pairs")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)


def main() -> None:
    FIG.mkdir(parents=True, exist_ok=True)
    strict = ROOT / "solutions" / "round1_strict.json"
    official = ROOT / "solutions" / "round1_official.json"
    for path, name, title in (
        (strict, "strict_packing.pdf", "Strictly feasible construction"),
        (official, "official_packing.pdf", "Official-tolerance construction"),
        (ROOT / "solutions" / "published_rorz.json", "witness_packing.pdf", "Public witness (prior art)"),
    ):
        rep = audit_file(path)
        draw_packing(path, FIG / name, title=f"{title}: R = {rep['official']['score']:.9f}")
    runs = sorted(
        p.name
        for p in (ROOT / "experiments" / "runs").iterdir()
        if any(arm in p.name for arm in ("default", "kickonly", "stiff", "confirm"))
    )
    convergence(runs, FIG / "pilot_convergence.pdf")
    overlap_areas(
        {
            "public witness": str(ROOT / "experiments" / "audits" / "published_rorz.audit.json"),
            "official-tolerance construction": str(ROOT / "experiments" / "audits" / "round1_official.audit.json"),
        },
        FIG / "overlap_areas.pdf",
    )
    print("figures written to", FIG)


if __name__ == "__main__":
    main()
