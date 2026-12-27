# Research plan: packing 15 unit semicircles in a circle

Forty-four rounds are archived as of December 27, 2026. The
[round 44 report](experiments/round44_report.md) records the accepted
score of 2.9485269315990124, rank 2 of 52, and certified strict bounds
of 2.834 < R* ≤ 2.948680774624. Use [the preflight workflow](README.md#compare-validation-paths)
for server comparisons. Earlier working notes retain historical hypotheses.

## 1. Research question and success criteria

Find a placement of 15 closed unit semicircles with disjoint interiors that minimizes the radius (R) of a containing circle. Produce an independently reproducible numerical construction, explain how it was found, and distinguish a best-known construction from a proof of global optimality. The competition-specific objective is the score returned by the pinned official harness after six-decimal rounding.

The indexed [Optimization Arena page](https://www.optimizationarena.com/packing) displays `2.94853`, a five-decimal public reference rather than a verified exact or current record. The [published Rory McMeekin repository](https://github.com/rorz/shape-packing-challenge) reports that the leaderboard's first place on 2026-11-04 was `2.9485269238856113` (a different entry, whose coordinates are not public) and that its own submitted entry was `2.948526966725367`; those historical reports must be refreshed before a record claim. This workspace has independently reproduced the public witness at `2.948526950912552` with the pinned local scorer. Recheck the live leaderboard at the start and end of solving. Compare exact scores and provenance, never just five-decimal display values. The official baseline is `3.50` in the [challenge repository](https://github.com/benedictbrady/shape-packing-challenge).

Deliverables at completion:

1. `solution.json`: exactly 15 `{x,y,theta}` records, all numeric fields explicitly stored to six decimal places.
2. An immutable record of the upstream scorer revision and a machine-readable official validation report containing the unrounded radius and enclosing-circle center.
3. An independent geometric audit of pair contacts, overlap margins, containment, and sensitivity to rounding; an SVG/PDF packing figure.
4. Search source, lockfile, commands, seeds, hardware, budgets, and an append-only ledger covering successes, failures, and discarded hypotheses.
5. An English arXiv-style paper with methods, ablations, limitations, citations, and a reproducibility appendix. A PDF may be built from LaTeX after the results stabilize.

## 2. Source audit and exact rules

The supplied `paradigm.xyz` URL did not load through the available browser. The accessible [challenge description](https://www.optimizationarena.com/packing/about) and [organizer's GitHub repository](https://github.com/benedictbrady/shape-packing-challenge) agree on the key rules:

- There are 15 semicircles of radius 1, with arbitrary position and orientation.
- A placement is `(x,y,theta)`; `(x,y)` is the center of its full disk, and `theta` (radians) points toward the curved side.
- All three submitted numbers are rounded to six decimal places before scoring. The [local CLI](https://github.com/benedictbrady/shape-packing-challenge/blob/main/run.py) does this with Python `round(..., 6)`.
- Every pair is checked for overlap. The [current source as inspected](https://github.com/benedictbrady/shape-packing-challenge/blob/main/src/semicircle_packing/geometry.py) constructs a 4096-vertex inscribed polygon for each arc and rejects an intersection area **greater than** `1e-6`. The prose says `< 1e-6`; the code's strict `>` means equality passes. Treat the code as the local operational definition and explicitly test threshold behavior against the pinned revision.
- The [scorer](https://github.com/benedictbrady/shape-packing-challenge/blob/main/src/semicircle_packing/scoring.py) computes a minimum enclosing circle (MEC) from sampled boundary points using an iterative Welzl routine, then adds analytic farthest points until its convergence criterion is met. The [configuration](https://github.com/benedictbrady/shape-packing-challenge/blob/main/src/semicircle_packing/config.py) sets 128 initial boundary samples per semicircle, overlap tolerance `1e-6`, and containment tolerance `1e-9`.
- The CLI report prints the radius to only six decimal places. To compare tighter candidates, import the pinned `validate_and_score` function after applying the CLI's six-decimal rounding and record the returned floating-point score to at least eight decimal places. Save the serialized JSON and file hash alongside that number.

**Source stability gate:** the official snapshot is pinned at `78a78626f098cd236f3a09bb2cb242f72951599d` under `vendor/official/`; see [UPSTREAM.md](UPSTREAM.md). Keep it unchanged and record file hashes and package versions for final results. Confirm whether the organizer has since updated its server-side scorer before asserting that local and server results agree. Never silently change the judge while comparing runs.

**Prior-art gate:** a [public semicircle optimizer](https://github.com/compusophy/pack-semicircles) already describes parallel tempering, simulated annealing, basin hopping, and local polishing. A [participant's account](https://rorz.io/writing/semicircle-packing) is linked from [Hacker News](https://news.ycombinator.com/item?id=50484234), although the original page was inaccessible in this browsing session. The public Rory McMeekin candidate is archived as `solutions/published_rorz.json`, with source commit, hash, and score in [solutions/SOURCES.md](solutions/SOURCES.md). Compare future solutions after permutation and rigid-motion normalization. A reproduction or symmetry transform is a baseline or tie, not a novel discovery. Credit any borrowed starting point, code, or idea in the paper.

## 3. Mathematical formulation and immediate deductions

Let $p_i=(x_i,y_i)$, $n_i=(\cos\theta_i,\sin\theta_i)$, and

\[
S_i=\{p_i+v:\|v\|_2\leq1,\;v\cdot n_i\geq0\},\qquad i=1,\ldots,15.
\]

The continuous geometric problem is

\[
\min_{p_i,\theta_i,c,R}R
\quad\text{such that}\quad
\operatorname{int}(S_i)\cap\operatorname{int}(S_j)=\varnothing\;(i<j),
\quad\max_{z\in S_i}\|z-c\|_2\leq R.
\]

There are 45 placement variables, plus the MEC center and radius. Translation and global rotation are gauge freedoms and can be fixed in an optimizer without restricting solutions. Shape labels are interchangeable; canonicalize only for hashing and deduplication, never during the objective calculation.

Each semicircle has area $\pi/2$, hence $\pi R^2\geq15\pi/2$ and

\[
R\geq\sqrt{15/2}=2.7386127875\ldots.
\]

This is only an area bound and is too weak to establish optimality near the displayed record. Seven opposing pairs can form seven full disks with one spare semicircle, but the problem does **not** require pairing. Pair structure, rings, curved/flat contacts, and asymmetry are search hypotheses to test rather than conclusions.

For a fixed container center $c$, the farthest point of $S_i$ is either an arc point in the direction $p_i-c$, if that direction lies within the curved half, or one of the two diameter endpoints. This gives a cheap exact containment constraint for local optimization. Pairwise nonoverlap is harder: develop a continuous contact/clearance surrogate for search, while retaining the official Shapely overlap check as the competition oracle. Compare any independent exact-shape verifier against the official polygon test at near-tangent placements.

## 4. Research hypotheses and staged search

| Stage | Question | Method | Advancement gate |
| --- | --- | --- | --- |
| A. Reproduce | Can the pinned harness score the upstream baseline, public candidates, and known control cases? | Run upstream tests and baseline; verify six-decimal rounding and near-tangency cases; audit prior-art provenance. | Matching expected validity and `3.50` baseline; published seeds labeled. |
| B. Feasible seeds | Which structural families produce low-radius valid layouts? | Opposing pairs plus a spare; partial pairing; radial fans; concentric/ring layouts; randomized orientations; mirror/rotationally constrained and unconstrained variants. | Keep every distinct valid topology and contact graph, not only the smallest radius. |
| C. Continuous improvement | Which local optimizer and constraint formulation is most effective? | Smooth overlap penalties with continuation; SLSQP/trust-region polishing; basin hopping or differential evolution on selected families; explicit container-center variables; angle normalization. | Officially valid improvement after rounding and independent audit. |
| D. Escape local basins | Are changes of contact topology necessary? | Remove/reinsert, flip one or more semicircles, pair break/reform, swaps, perturb-and-repolish, restarts from archived candidates. | New distinct valid topology or improved radius at equal budget. |
| E. Precision | How much is lost to rounding, and can the final contact system be tightened? | Optimize with a margin, project onto the six-decimal grid, locally search neighboring grid points, re-polish contact equations. | Official validation on serialized JSON plus stable margin. |
| F. Certification | What exactly can be claimed? | Rerun from a clean pinned checkout; independent geometry audit and plotting; if feasible, interval bounds for every pair and boundary. | Separate competition validity, strict geometric validity, and any proved bound. |

The first pilot should compare a small, predeclared set of methods under equal resources. Adapt the second round from measured failure modes and contact graphs. Avoid spending most compute on cosmetic sixth-decimal changes before a robust feasible topology is found. The equal-circle [iterated dynamic thresholding work](https://github.com/XiangjingLai/circle-packing) provides a methodological analogy for perturbation and local improvement, not a direct solution to freely oriented semicircles.

## 5. AutoResearch protocol adapted to this problem

The [original AutoResearch project](https://github.com/karpathy/autoresearch) uses a fixed judge, one measurable objective, a bounded run, an experiment log, and a keep/discard loop. Here the frozen judge is the pinned organizer scorer; the mutable surface is the solver strategy and its configuration; the primary metric is the **best valid six-decimal official radius** found in a fixed budget. Invalid candidates have no score. Record strict-shape status as a second, separate column, not as a hidden adjustment to the primary metric.

- **Before a run:** state one falsifiable hypothesis, base candidate hash, solver revision, configuration, seed list, time limit, CPU/core count, and expected observation. Freeze these in a run manifest.
- **Budget:** pilot runs use 5 minutes wall time on one process and the same hardware; confirmation runs use a predeclared longer budget (provisionally 20 minutes). Log actual CPU and wall time. Change budgets only between labeled experiment rounds.
- **During a run:** checkpoint every new officially valid incumbent immediately. Keep invalid candidates and diagnostics in run artifacts; never present a smooth surrogate score as a valid result.
- **After a run:** serialize six-decimal JSON, score it with the frozen judge, independently recheck geometry, and append a ledger row with `keep`, `discard`, `invalid`, `timeout`, or `crash`. Save full stdout/stderr and the best candidate hash. Do not erase unsuccessful trials.
- **Selection:** retain a candidate if it improves the official radius or adds a distinct useful topology; prefer simpler code at equal performance. A numerical gain smaller than validation or repeatability noise needs repeated confirmation.
- **Replicates and ablations:** use identical predeclared seed sets for method comparisons, run enough seeds to show variation, and disable each main search component once in an ablation. Report median/best plus the number of valid runs and total compute; do not select only the lucky seed for method claims.
- **Stopping and writing:** run the planned pilot and refinement rounds, then stop when the declared compute budget is exhausted or marginal gains plateau across at least two rounds. Publish the best verified construction even if it does not beat the public board. There is no indefinite run requirement for this bounded research deliverable.

The ledger schema will include `run_id, timestamp_utc, hypothesis, method, solver_commit, scorer_commit, config_hash, seed, budget_s, wall_s, cpu_s, best_official_radius, valid, strict_shape_status, candidate_sha256, status, notes`. Every paper table row must trace to a run ID and retained artifact.

## 6. Agent-ready codebase and MiniMax orchestration

The proposed repository shape is:

```text
README.md                  entry point and one-command reproduction
RESEARCH_PLAN.md           research contract and source trail
program.md                 task contract for the coding agent
pyproject.toml / uv.lock    pinned environment and quality tools
src/semicircle_packing/    typed geometry, objectives, optimizers, IO, CLI
tests/                     geometry and scorer parity tests
upstream/                  pinned, unmodified challenge harness or fetch script
experiments/               immutable manifests, JSONL/TSV ledger, plots, logs
solutions/                 verified candidates and final solution.json
paper/                     English LaTeX source, figures, references, PDF
```

Use small typed functions, explicit units and angle conventions, deterministic random generators, pure geometry where practical, and a single CLI for `baseline`, `search`, `validate`, `plot`, and `report`. Keep optimizer internals separate from the official validation adapter. Automate formatting, linting, type checks, and meaningful geometric regression tests; document exact commands and fail on missing artifacts. Do not create a second mutable copy of the official scorer as the judge.

**Local MiniMax Code contract:** the user starts `mcode` and authenticates `MiniMax-M4` separately. The agent reads [AGENTS.md](AGENTS.md) and [program.md](program.md), then performs one bounded round at a time with specific hypotheses, fixed budgets, required manifests, official checks, and unique artifact paths. It reports to the user after every round. Distinct concurrent runs use isolated worktrees and must not overwrite one another's candidates or ledger. Do not claim MiniMax results from work performed by another model.

## 7. Paper plan and claim discipline

Manuscript work is paused after round 43 until official first place.
Keep the experimental records and provenance current.

Working title: **Computational Search for Dense Packings of Fifteen Unit Semicircles in a Circle**.

1. Abstract: numerical upper bound, validation standard, search budget, and main insight.
2. Introduction and related work: packing context, distinction from full circles, prior heuristics, public benchmark.
3. Problem definition: exact semicircle set, objective, area lower bound, gauge freedoms, competition rounding and tolerance.
4. Geometry and validation: farthest-point/containment derivation, pair-contact classes, official versus independent checks.
5. Search methodology: initialization families, local/global moves, penalty schedule, six-decimal projection, reproducibility protocol.
6. Results: best construction, contact graph and figure, all method/seed outcomes, ablations, runtime, comparison to baseline and board snapshot.
7. Discussion and limitations: remaining gap to $\sqrt{7.5}$, local minima, scorer polygon approximation, numeric sensitivity, no unsupported optimality claim.
8. Reproducibility appendix: pinned code and environment, commands, machine, seeds, exact JSON, run ledger, score and validation output.

Use the words **construction** and **upper bound** for a validated candidate. A claim that $R$ is globally minimal requires a separate rigorous lower bound matching the construction; the area bound alone cannot provide it. If a candidate exploits the official area tolerance yet has actual positive-area overlap, report it only as an official-score result, with its geometric status clearly stated, and keep it out of a strictly feasible packing theorem.

## 8. Immediate next actions for the local MiniMax Code agent

1. Read the agent instructions and verify the locked environment, pinned upstream tests, baseline, and published candidate.
2. Audit the published candidate's actual overlap and contact geometry, then predeclare round 1 hypotheses and budgets.
3. Execute the bounded pilot sequence in `program.md`; preserve every result and report the round to the user.
4. Continue evidence-led rounds, independently verify the best original candidate, and resume the English paper once first place is confirmed.
5. Submit the independently generated final candidate if the user-provided Paradigm credential and official API are available; record the result without exposing the key. Never submit the attributed public witness as a new result.
