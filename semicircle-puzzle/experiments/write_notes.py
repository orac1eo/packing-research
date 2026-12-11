"""Write notes.md for every recorded run from its artifacts and the round log."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RUNS = ROOT / "experiments" / "runs"

OBSERVATIONS = {
    "default": (
        "Did not reach the deep basin within 300 s at the concurrent throughput of about 19 "
        "relaxations per second. The void-reinsertion move is a large perturbation in a dense packing "
        "and most of its trials are rejected."
    ),
    "kickonly": (
        "Reached the deep basin in two of three seeds; the remaining seed stalled near 2.9635. "
        "Kick moves are cheaper than reinsertion and perturb fewer shapes."
    ),
    "stiff": (
        "Executed about twice as many steps thanks to cheaper relaxations but stalled at higher radii: "
        "a stiff first stage cannot resolve the large overlaps of a perturbed packing."
    ),
    "confirm": (
        "Reached the deep basin within the first two minutes (2.948704489 at 118 s) and never improved "
        "on it in the remaining eighteen minutes. The best soft proxy improved to 2.948635, but the "
        "strict polish stayed at 2.948704489, slightly above the best pilot's 2.948699."
    ),
    "h4": (
        "The strict lattice refinement removes the clearance margin of the polished state. The "
        "tolerance polish saturates the official area limit but its per-pair areas oscillate by a few "
        "percent between rounds, so the kept candidate is the best rounded state that the judge accepts."
    ),
    "hop": (
        "Post-hoc addition, not predeclared. Kicks of one or two shapes followed by a fast tolerance "
        "polish explore local minima of the official-tolerance landscape, which differ from the strict "
        "ones. Seed 31: 151 trials, best 2.948531798. Seed 32: 159 trials, best 2.948531709."
    ),
    "finalize": (
        "Lattice refinement of the best hop candidate under the official criterion lowered the radius "
        "from 2.948531709 to 2.948530719 with a largest official intersection area of 9.88e-7."
    ),
}

EXTRA = {
    "r1_h4_precision": (
        "First attempt. The official-tolerance part crashed after the polish because the runner "
        "unpacked the polish result as three values (ValueError); the strict result of this attempt is "
        "identical to the rerun r1_h4_precision_v2, which fixed the unpacking."
    ),
}


def load(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}


def describe(run: Path) -> str:
    manifest = load(run / "manifest.json")
    summary = load(run / "summary.json")
    lines = [f"# {run.name}", ""]
    lines.append(f"- Hypothesis: {manifest.get('hypothesis', 'n/a')}")
    lines.append(f"- Method: {manifest.get('method', 'n/a')}")
    lines.append(f"- Seed: {manifest.get('config', {}).get('seed', manifest.get('seed', 'n/a'))}")
    lines.append(f"- Solver revision: {manifest.get('solver_revision', 'n/a')}; kernel {manifest.get('kernel', 'n/a')}")
    lines.append(f"- Source: {manifest.get('source', 'random initial state')}")
    lines.append("")
    lines.append("## Outcome")
    lines.append("")
    for name in ("candidate.json", "strict.json", "official.json"):
        path = run / name
        if not path.exists():
            continue
        audit_name = "audit.json" if name == "candidate.json" else f"audit_{name.split('.')[0]}.json"
        audit = load(run / audit_name)
        official = audit.get("official", {})
        exact = audit.get("exact", {})
        lines.append(
            f"- {name}: officially valid {official.get('valid')}, radius {official.get('score')}, "
            f"strict status {audit.get('strict_shape_status')}, smallest clearance "
            f"{exact.get('min_pair_clearance')}, largest true overlap area "
            f"{exact.get('max_overlap_area_upper_bound')}"
        )
    if summary:
        lines.append(
            f"- Search: {summary.get('steps', summary.get('trials'))} steps, "
            f"{summary.get('relaxations', 'n/a')} relaxations, {summary.get('checkpoints')} checkpoints, "
            f"best proxy {summary.get('best_proxy_radius')}, wall {summary.get('wall_s', 0):.1f} s, "
            f"cpu {summary.get('cpu_s', 0):.1f} s"
        )
    lines.append("")
    lines.append("## Observations and failure modes")
    lines.append("")
    key = next((k for k in OBSERVATIONS if k in run.name), None)
    lines.append(OBSERVATIONS.get(key, "No observation recorded."))
    if run.name in EXTRA:
        lines.append("")
        lines.append(EXTRA[run.name])
    lines.append("")
    lines.append("## Next hypothesis")
    lines.append("")
    lines.append(
        "Search directly under an official-tolerance proxy (type-aware penetration allowances inside "
        "the relaxation) so that basins are ranked by the criterion they are finally judged by."
    )
    lines.append("")
    return "\n".join(lines)


def main() -> None:
    for run in sorted(RUNS.iterdir()):
        if (run / "manifest.json").exists():
            (run / "notes.md").write_text(describe(run), encoding="utf-8")
            print("wrote", run / "notes.md")


if __name__ == "__main__":
    main()
