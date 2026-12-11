"""Write notes.md for every recorded run from its artifacts and the round log."""

from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RUNS = ROOT / "experiments" / "runs"

# Round-2 entries come first: the match is by substring and "hop" also occurs in round-2 names.
OBSERVATIONS: list[tuple[str, str]] = [
    (
        "r3_anneal_ceiling",
        ("Annealing from the infeasible margin-polish state back into the feasible set costs about "
        "7.5e-6 of radius and lands worse than the candidate we already had. The state is not a "
        "ceiling: the fixed per-contact margins are only valid for the geometry they were computed "
        "for, and the polish changes the geometry."),
    ),
    (
        "r3_anneal",
        ("Simulated annealing over the six-decimal rounding. Starting from our submitted candidate, "
        "300 s and 16,956 trials at 20 % acceptance lowered the officially valid radius from "
        "2.948529101 to 2.948528980 while keeping every area within the budget. The method works; the "
        "gain is small because the candidate is already close to what the pipeline can reach."),
    ),
    (
        "r3_push_witness",
        ("The round-2 pipeline applied to the public witness basin. Continuing the tolerance polish "
        "from the witness file's penetration depths gave 2.948528804, worse than the file's own "
        "2.948526924: our pipeline does not transfer to that basin."),
    ),
    (
        "r3_robust",
        ("Margin polish with one fixed penetration per contact, intended as a ceiling. It does not "
        "converge (14 to 15 of 30 contacts violate their margin after 200 outer iterations) and the "
        "rounded state has a largest area of 7.5e-6 to 7.8e-6, so the radius it reports is not a "
        "ceiling. The ceiling estimate was withdrawn."),
    ),
    (
        "r3_ceiling",
        ("Per-contact measurement of the tolerance gain. The single-contact gains add up to the "
        "all-at-once gain within 1 %, but both come from margin polishes and share their defect, so "
        "they are consistent with additivity without establishing it. The strict radii under identical "
        "settings are the result that stands: the witness basin is 8.6e-6 smaller."),
    ),
    (
        "r2_pool_rank",
        ("Screened 150 pooled states with a 10-round tolerance polish and verified the best ten with "
        "the judge. The best verified state reached 2.948531491, above the incumbent 2.948530719: no "
        "pooled state beats our own basin under the official criterion. All 150 screened states have "
        "the same contact census (6 arc-arc, 20 arc-flat, 4 flat-flat), so the pool is one basin and "
        "not a set of basins."),
    ),
    (
        "r2_pool",
        ("Kick-only hopping from random states, pooling every distinct relaxed minimum below a proxy "
        "radius of 2.9495. Seeds 43 and 44 reached the round-1 basin (2.948705 and 2.948693 strict); "
        "seeds 41 and 42 stalled above 2.953. The pool cap did not work as declared: a full pool only "
        "added better states and never removed the worst one, so the pools grew to 6007 and 5517 "
        "members and the ranking used the best 150 by proxy radius. The distance-and-orientation "
        "fingerprint does not isolate basins: one 600 s run produced 6007 distinct fingerprints."),
    ),
    (
        "r2_push_ra",
        ("Rounding-aware per-pair targets at 0.99e-6. The target of every pair whose rounded area "
        "approached the tolerance was lowered each round, which converged to a valid but conservative "
        "state (2.948531204). The adaptation is too aggressive; a variant that only relaxes the pairs "
        "with slack would be the next attempt."),
    ),
    (
        "r2_push",
        ("The tolerance polish continued from the incumbent's penetration depths at a raised area "
        "target, followed by a six-decimal grid repair and an official-criterion lattice descent. The "
        "target sweep from 0.96e-6 to 0.99e-6 improves the radius monotonically up to 0.985e-6 "
        "(2.948528936) and fails at 0.99e-6: after rounding every state is invalid and the repair "
        "stalls at 1.0047e-6, because in a jammed packing one grid step cannot lower one contact's "
        "area without raising another."),
    ),
    (
        "r2_hop",
        ("The hop navigates by the unrounded polished radius, which is better than what survives "
        "rounding. At 0.99e-6 the checkpoint repair produced only 2.948682; at 0.98e-6 the hop reached "
        "2.948531178, above the incumbent. Restarting the polish from strict feasibility after every "
        "kick is weaker than continuing from the current depths."),
    ),
    (
        "r2_contacts",
        ("Contact-graph isomorphism of the round-1 candidates and the public witness, and the gain "
        "analysis over the ranked pool. The three round-1 seeds and our strict candidate are mutually "
        "isomorphic; the public witness is not isomorphic to them. All 150 pooled states share one "
        "census, so the census cannot explain the gain difference between our basin and the witness "
        "basin."),
    ),
    (
        "default",
        ("Did not reach the deep basin within 300 s at the concurrent throughput of about 19 "
        "relaxations per second. The void-reinsertion move is a large perturbation in a dense packing "
        "and most of its trials are rejected."),
    ),
    (
        "kickonly",
        ("Reached the deep basin in two of three seeds; the remaining seed stalled near 2.9635. "
        "Kick moves are cheaper than reinsertion and perturb fewer shapes."),
    ),
    (
        "stiff",
        ("Executed about twice as many steps thanks to cheaper relaxations but stalled at higher radii: "
        "a stiff first stage cannot resolve the large overlaps of a perturbed packing."),
    ),
    (
        "confirm",
        ("Reached the deep basin within the first two minutes (2.948704489 at 118 s) and never improved "
        "on it in the remaining eighteen minutes. The best soft proxy improved to 2.948635, but the "
        "strict polish stayed at 2.948704489, slightly above the best pilot's 2.948699."),
    ),
    (
        "h4",
        ("The strict lattice refinement removes the clearance margin of the polished state. The "
        "tolerance polish saturates the official area limit but its per-pair areas oscillate by a few "
        "percent between rounds, so the kept candidate is the best rounded state that the judge accepts."),
    ),
    (
        "hop",
        ("Post-hoc addition, not predeclared. Kicks of one or two shapes followed by a fast tolerance "
        "polish explore local minima of the official-tolerance landscape, which differ from the strict "
        "ones. Seed 31: 151 trials, best 2.948531798. Seed 32: 159 trials, best 2.948531709."),
    ),
    (
        "finalize",
        ("Lattice refinement of the best hop candidate under the official criterion lowered the radius "
        "from 2.948531709 to 2.948530719 with a largest official intersection area of 9.88e-7."),
    ),
]

NEXT_ROUND1 = (
    "Search directly under an official-tolerance proxy (type-aware penetration allowances inside "
    "the relaxation) so that basins are ranked by the criterion they are finally judged by."
)
NEXT_ROUND3 = (
    "Search for a basin whose strict radius is at most 2.948685 with a realised tolerance gain of "
    "at least 1.6e-4. The strict radius is the quantity that can be measured reliably; the gain is "
    "the tie-breaker. No reliable ceiling exists for either known basin."
)
NEXT_ROUND2 = (
    "Give flat-edge contacts a lower area target than arc contacts, because six-decimal rounding "
    "changes their intersection area by more than the tolerance itself, and let the tolerance hop "
    "continue from the current penetration depths instead of restarting from strict feasibility."
)

EXTRA = {
    "r1_h4_precision": (
        "First attempt. The official-tolerance part crashed after the polish because the runner "
        "unpacked the polish result as three values (ValueError); the strict result of this attempt is "
        "identical to the rerun r1_h4_precision_v2, which fixed the unpacking."
    ),
    "r2_push_full": (
        "The runner reported status crash although the run did not crash: the status variable was "
        "initialised to crash and only a valid candidate set it to keep, so 'no officially valid state' "
        "was recorded as a crash. The log shows all 60 polish rounds invalid after rounding. The "
        "runner was fixed afterwards (status invalid, crash only on an exception)."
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
    if not (run / "candidate.json").exists() and not summary:
        lines.append("- No candidate file and no search summary: see run.log for the outcome.")
    lines.append("")
    lines.append("## Observations and failure modes")
    lines.append("")
    key = next((k for k, _ in OBSERVATIONS if k in run.name), None)
    lines.append(dict(OBSERVATIONS).get(key, "No observation recorded."))
    if run.name in EXTRA:
        lines.append("")
        lines.append(EXTRA[run.name])
    lines.append("")
    lines.append("## Next hypothesis")
    lines.append("")
    if run.name.startswith("r3_"):
        lines.append(NEXT_ROUND3)
    elif run.name.startswith("r2_"):
        lines.append(NEXT_ROUND2)
    else:
        lines.append(NEXT_ROUND1)
    lines.append("")
    return "\n".join(lines)


def main() -> None:
    for run in sorted(RUNS.iterdir()):
        if (run / "manifest.json").exists():
            (run / "notes.md").write_text(describe(run), encoding="utf-8")
            print("wrote", run / "notes.md")


if __name__ == "__main__":
    main()
