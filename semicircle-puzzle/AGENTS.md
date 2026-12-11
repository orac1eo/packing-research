# Agent Instructions

This workspace is for MiniMax M4 research on the 15-semicircle packing problem. Read `README.md`, `program.md`, `RESEARCH_PLAN.md`, `UPSTREAM.md`, and `solutions/SOURCES.md` before changing code.

## Boundaries

- Treat `vendor/official/` as immutable. Its pinned `validate_and_score` result after six-decimal rounding is the competition oracle. Do not alter the scorer, its constants, or the baseline to improve a result.
- This directory is under a parent Git repository. Check the Git top level and stage or revert only `semicircle-puzzle/` paths. Never reset, clean, or overwrite unrelated paths in the parent repository.
- Keep all repository documentation, code comments, logs, figure labels, and the final paper in English.
- Never put API keys, tokens, cookies, account identifiers, or private endpoint responses into source files, Git history, shell command arguments, experiment manifests, or agent prompts. Read secrets from the environment only. Never print them.
- A public candidate in `solutions/published_rorz.json` is prior art. Cite it when used as a seed; compare any claimed improvement against it and the current leaderboard. Do not present a copied, reordered, translated, or rotated public packing as a discovery.
- Distinguish official validity from strict geometric nonoverlap. The official polygon area tolerance can accept a positive-area intersection. State which standard each claim satisfies.

## Research loop

- Execute one bounded round at a time according to `program.md`. Predeclare hypotheses, seeds, and budgets. Preserve successful and unsuccessful results in `experiments/`.
- After **every round**, report the best official radius, validity, candidate provenance, compute used, failed ideas, and the next round's hypotheses to the user before continuing.
- Favor small typed modules, deterministic seeds, explicit units, reproducible commands, and simple interfaces. Keep optimizer code separate from the frozen judge adapter. Add tests for real geometric or scoring risks.
- Before accepting a candidate, serialize the exact 15-object JSON, score that file with `semipack validate`, and keep the unrounded returned radius and file hash. Run the independent geometric audit described in the plan.
- Run the project and upstream tests plus lint before finalizing a code change. Record any unavailable check.
- Use low-cost subagents for independent experiments and ordinary local processes
  for enumeration. Reserve Astra for fundamental research questions.
- Commit verified research milestones locally, scoped to this puzzle. The user
  authorized GitHub pushes after completed research stages on 2026-12-11.
  Push only after the stage report, validation and tests are complete.

## Submission and paper

The user authorized automatic submission after strategy research. Submit only a verified, independently generated candidate, never the public witness unchanged or disguised by symmetry. Use the official Paradigm Puzzles API documentation and a credential supplied privately through `PARADIGM_PUZZLES_API_KEY`. Respect the venue's cooldown, avoid duplicate submissions, and save a redacted request/response record with the candidate hash, exact score, and submission ID. If the credential or endpoint is unavailable, keep the validated candidate and report the blocker; do not invent a submission.

Write an English arXiv-style paper after the experiments. Include the mathematical model, a numerical upper bound, methods, negative results, ablations, contact geometry, scoring caveats, citations, and exact reproduction commands. Do not claim a global optimum without a matching rigorous lower bound.
