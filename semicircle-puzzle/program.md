# MiniMax M4 AutoResearch Program

This file is the active research contract for the local MiniMax Code agent. The user starts `mcode` in this repository. Rounds 1 through 50 are archived. Read the [latest report](experiments/round50_report.md) before declaring a new round.

The user has prioritized reaching first place on the official leaderboard.
Defer writing, editing and rebuilding the paper until first place is
confirmed. Continue recording reproducible runs and short round reports.

## Objective and fixed evaluator

Minimize the radius returned by the pinned organizer scorer for exactly 15 unit semicircles. The primary metric is the best **officially valid** radius of the serialized six-decimal JSON. The pinned scorer lives in `vendor/official/`; the adapter is `semipack validate FILE`. Record strict geometric status separately. Never rank invalid candidates by a surrogate objective.

Record the best pinned score and the best accepted score separately.
Use `semipack preflight FILE` to inspect the empirical signed-angle
verdict. Use `semipack preflight --online FILE` to validate the exact
six-decimal poses before a server claim. Preserve the input bytes of
strict witnesses because reducing angles and rounding can change
separation. Use `python3 -I experiments/r12_certificate.py` to verify
the historical round 12 witnesses. Run
`python3 -I experiments/r36/graph_certificate.py` to check both new
strict constructions and their noncongruence.

## Known controls

- `vendor/official/solution.json`: official baseline, radius `3.5`.
- `solutions/published_rorz.json`: attributed public witness, radius `2.948526950912552`; use as a seed or comparison only. The independent audit confirms positive-area intersection.

## One research round

1. Read the previous ledger and report. Declare up to four falsifiable hypotheses, each with a method, starting candidate, seed list, expected observation, and fixed resource budget.
2. Use one process and a five-minute wall-clock budget per pilot experiment unless the round manifest explicitly sets another common budget. Keep method comparisons on the same hardware and seed set. Record actual wall and CPU time.
3. Save a run manifest before execution. Use a unique `experiments/runs/<run_id>/` directory. Save logs, checkpoints, config, code revision or source hash, and every valid incumbent. Do not overwrite another run.
4. Score each retained JSON with the frozen official judge after six-decimal rounding. Log validity, unrounded radius, MEC center, candidate SHA-256, and strict-shape audit status. Failed and timed-out experiments get ledger rows too.
5. Keep a solver change if it improves the verified radius or adds a genuinely distinct promising topology; prefer a simpler method at equal performance. Rerun tiny improvements to rule out chance or rounding artifacts.
6. **Report the round to the user**: table of every hypothesis and best valid radius, the best candidate's provenance and validation, compute used, lessons, and a concrete next-round proposal. Then continue with the next round unless the user stops you.

Round 1 began by reproducing the baseline and public witness, auditing the published contact geometry, and comparing a small set of distinct seed/topology or local-improvement strategies. Avoid repeating the public fork's documented searches without a new hypothesis. Later rounds may use remove/reinsert, pair-breaking, contact changes, local constrained polishing, and six-decimal lattice refinement. The [research plan](RESEARCH_PLAN.md) gives the full strategy menu and paper requirements.

## Final gate

When gains plateau across two rounds or the declared compute budget is exhausted, independently revalidate the best original candidate from a clean environment, preserve the validation record and submit automatically if the conditions in `AGENTS.md` are met. Report the exact API outcome. If no original valid candidate is found, report that result and do not submit the attributed public witness as your own work.
