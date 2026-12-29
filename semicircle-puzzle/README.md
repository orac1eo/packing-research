# Semicircle Packing Research

Place fifteen freely oriented unit semicircles in the smallest enclosing
circle. This project compares strict nonoverlap with the polygon tolerance
used by [Paradigm Puzzles](https://www.paradigm.xyz/puzzles/packing/about).

[Round 51 report](experiments/round51_report.md) · [English paper through round 43](paper/main.pdf) · [Candidate validation](experiments/round40_validation.json) · [Provenance](solutions/SOURCES.md) · [Ledger](experiments/results.tsv)

## Results after round 51

**Rank 2 of 52 at 13:53 UTC on December 29, 2026.** Paradigm accepted
the independent [round 40 grid](solutions/round40_official.json) at
**2.9485269315990124**, tied with the third entry and 7.71 × 10⁻⁹
above the leader. See the [receipt](experiments/submissions/submission_20261227T163721Z_adf79c98faff.json)
and [official standings](experiments/leaderboard_r51_end.json).
A [rational certificate](experiments/runs/r40d_equality/result.json)
proves that the true enclosing radius is unchanged from round 15.

The [linear mobility bound](experiments/r14c.md) motivates fixing five
centers before a [joint integer correction](experiments/r14b/README.md).
[Eliminating the common translation](experiments/round15_report.md)
identified an angle missing from both earlier shortlists. A
[three-step exclusion](experiments/r17c/README.md) rules out a
leaderboard-scale improvement in true radius by changing any or all
of the 45 coordinates by up to three steps in the exact polygon model.
The [round 17 report](experiments/round17_report.md) separates this
local result from the new strict lower bound. [Round 18](experiments/round18_report.md)
tested 55,478 second choices at fixed orientations. [Round 19](experiments/round19_report.md)
separated the two angle grids of nearly parallel diameter contacts.
[Round 20](experiments/round20_report.md) tested coordinated changes
of up to seven steps in the four relative centers.
[Round 21](experiments/round21_report.md) identified a second supporting
triangle that forces centers 0 and 5 to move when 2 and 11 are anchored.
[Round 22](experiments/round22_report.md) found two groups of integer
constraints that each block a one-step support change in the local
linear model. [Round 23](experiments/round23_report.md) tested these
blocks across orientations. [Round 24](experiments/round24_report.md)
identified 18 smaller enclosing circles in three frames. The pinned
scorer rejected all 18 for overlap. [Round 25](experiments/round25_report.md)
excluded nearby repairs and identified a failed linear approximation
at two nearly opposing diameters. [Round 26](experiments/round26_report.md)
ruled out four-step changes in centers relative to body 1 and in
angles about four starting grids in the exact polygon model. The
absolute four-step box remains open. [Round 27](experiments/round27_report.md)
accelerated a fixed 2,401-trial workload by 13.05 times by reusing
lattice bases and propagating every wall triple. [Round 28](experiments/round28_report.md)
tested 261,080 profiled frames including repeats. All 328 below-target
leaves failed the contact-area checks. [Round 29](experiments/round29_report.md)
proved that four fixed neighbors prevent local repair of body 13
on the four archived failures. [Round 30](experiments/round30_report.md)
moved the accepted assignment from rank 36,842 to 61 in a bank of
535,947 by estimating the cost of completing integer poses.
[Round 31](experiments/round31_report.md) compared the full area budget
with the internal safety margin and excluded four-body repairs within
32 steps on the four saved rejections. [Round 32](experiments/round32_report.md)
tested quarter turns and nearby integer changes on ten grids. Neither
experiment improved the competition score.
[Round 33](experiments/round33_report.md) ruled out five-body repairs
within 32 steps on four rejected grids by bounding both diameter angles.
[Round 34](experiments/round34_report.md) excluded two wider boxes
around rejected frame 345 with one enumerator. Independent replays
timed out. The same boxes remain open for the accepted grid.
[Round 35](experiments/round35_report.md) recovered a second competitive
branch from seed 44. [Round 36](experiments/round36_report.md) gave
two [noncongruent strict constructions](paper/figures/switch36.pdf)
by reflecting twelve bodies and tightening both packings. The best
alternate printed grid scored 2.948526950268147.
[Round 37](experiments/round37_report.md) compared the two completions
at 64,764 identical printed cores. Within seven grid steps per component,
a repair of rejected frame 9353 at the leading radius must move at
least 12 bodies in the exact polygon model.
[Round 38](experiments/round38_report.md) retained 59 of 72 unrounded
equality controls using quadratic contact costs. The integer search
found no new valid grid.
[Round 39](experiments/round39_report.md) released all 28 relative center
coordinates. At two relaxed targets, the same orientation admitted
multiple valid core layouts. Near the leader, none of the 117,770
orientation and branch visits yielded a full grid.
[Round 40](experiments/round40_report.md) estimates the volume of
feasible shell coordinates and measures how the integer grid changes
the ranking. Two support triangles eliminate all twelve incumbent
paths at the leading radius.
[Round 41](experiments/round41_report.md) rules out matching the
leading radius within seven relative position steps and six angle
steps of the accepted grid in the ideal polygon model. Its batched
enumerator ran 3.07 times as fast on the matched workload.
[Round 42](experiments/round42_report.md) traces 42 smaller rejected
grids to two center sets and identifies a minimal conflict between
two contact inequalities after allowing the centers to move.
[Round 43](experiments/round43_report.md) certifies that a single
partial reflection of three fixed strict packings can yield only the
two known near-neighbor graphs. Projecting a rotating simplex found
39,751 additional core assignments across the two branches. Six tilt
choices per assignment yielded no complete grid in the narrow search.
[Round 44](experiments/round44_report.md) tested two radial cuts,
new wall arrangements and unrestricted exchanges of pose templates.
A stricter diversity filter led to layouts with 31 near pairs, one
more than the accepted family. Their larger radii persisted under
polygon fitting. [Round 45](experiments/round45_report.md) found a
28-contact layout at 2.9503751364526503. Enlarging the residual window
recovered 15 of 15 archived layouts but gave no new best score.
[Round 46](experiments/round46_report.md) found a mirror partner for that family and tested a partial norm screen that preserved the wide historical controls.
[Round 47](experiments/round47_report.md) recovered two cores missed by the angle correction. Neither gave a complete layout.
[Round 48](experiments/round48_report.md) tested 30 displaced windows and a 29-dimensional fixed support search.
[Round 49](experiments/round49_report.md) reduced the one-fixed search to 27 integer variables and recovered seven historical support pairs.
[Round 50](experiments/round50_report.md) finished both support lists and measured a numerical margin that missed one historical control.
[Round 51](experiments/round51_report.md) matched feasible translation intervals along a common support circle and reproduced all 48 nested enumeration controls.
Manuscript updates are paused until official first place.

| File or reference | Radius | Interpretation |
| --- | ---: | --- |
| [Strict A](experiments/runs/r36a_strict/a.json) and [strict B](experiments/runs/r36a_strict/b.json) | ≤ 2.948680774624 | Certified strict upper bound, use the printed decimals verbatim |
| [Six-decimal construction](solutions/round12_strict.json) | 2.9486813311765308 | Pinned score, strictly separated at certified radius 2.948681331177 |
| [Accepted round 40 grid](solutions/round40_official.json) | 2.9485269315990124 | One binary64 step lower, same geometric radius, true overlap |
| [Previous accepted grid](solutions/round15_official.json) | 2.948526931599013 | Same pinned and server score, true overlap |
| [Rejected round 9 B file](solutions/round9_official.json) | 2.948527007600558 | Pinned score only, five server overlap pairs |
| [Public control](solutions/published_rorz.json) | 2.948526950912552 | Prior art by R. McMeekin |
| [Leaderboard minimum](experiments/leaderboard_r51_end.json) | 2.9485269238856113 | Leading score at 13:53 UTC |

The [206-circle proof](paper/r17bound.tex) and [strict upper
certificate](experiments/r36/verify36.py) give **2.834 < R* ≤ 2.948680774624**
for disjoint interiors. The lower bound in the idealized polygon-area
model is 2.8310566. The contest entry has genuine overlap.

The [obstruction witnesses](experiments/r13b/README.md) show why further
progress requires more geometric information. A fractional example limits
common additive point weights at 2.837. An integral list passes all radial
length tests at 2.865 yet violates the cyclic order constraint on two rings.
Neither list provides a feasible packing. The [contact analysis](experiments/r13c_stress.md)
examines the independent competition state.

## Compare validation paths

`semipack validate` runs the frozen local scorer. For multi-turn angles
it also warns on stderr about the predicted server result.
`semipack preflight` reports both verdicts and the affected indices.
The empirical model wraps each serialized angle to the signed principal
range and rounds again to six decimals. It reproduced [18 of 18 held-out
verdicts](experiments/runs/r12a_holdout/result.json), including the
reported pairs. For an authoritative check, add `--online` to send
the rounded poses to the [public validation endpoint](https://www.paradigm.xyz/puzzles/api-docs).
This command never submits. Exit codes are 0 for success, 1 for a failed
check and 2 for an unavailable preflight or a usage error.

```bash
.venv/bin/semipack preflight --online solutions/round40_official.json
```

## Reproduce

Use Python 3.11 or later, uv and a C++17 compiler for the grid search.
From this directory run the following commands.

```bash
uv sync --locked --cache-dir .cache/uv
.venv/bin/pytest -q tests vendor/official/tests
.venv/bin/ruff check src tests experiments/*.py experiments/r13a experiments/r13b experiments/r14b experiments/r15 experiments/r17a experiments/r17b experiments/r17c experiments/r18 experiments/r19 experiments/r20 experiments/r21 experiments/r23 experiments/r24 experiments/r25 experiments/r26 experiments/r27 experiments/r28 experiments/r29 experiments/r30 experiments/r31 experiments/r31b experiments/r32 experiments/r33 experiments/r33a experiments/r34 experiments/r34a experiments/r35 experiments/r35b experiments/r36 experiments/r37 experiments/r37c experiments/r38 experiments/r39 experiments/r39c experiments/r40 experiments/r40a experiments/r41 experiments/r41a experiments/r42 experiments/r42b experiments/r43 experiments/r43b experiments/r44 experiments/r44b experiments/r44c experiments/runs/r19d_diagnostic experiments/r45 experiments/r45a experiments/r45b experiments/r46 experiments/r46a experiments/r46b experiments/r47 experiments/r47b experiments/r47c experiments/r48 experiments/r48b experiments/r49 experiments/r49c experiments/r50 experiments/r51
python3 experiments/r15_support.py
.venv/bin/python experiments/r16_verify.py --rebuild-pairs
python3 -I experiments/r14c_mobility.py
c++ -O3 -std=c++17 experiments/r17a/replay.cpp -o .cache/r17integer
.cache/r17integer experiments/runs/r17a_bound/2.834_210a.txt
PYTHONPATH=experiments .venv/bin/python experiments/r17c/check.py 3
python3 -I experiments/r13b/verify.py
python3 -I experiments/r12_certificate.py
python3 -I experiments/r36/graph_certificate.py
.venv/bin/semipack validate solutions/round12_strict.json
.venv/bin/semipack preflight solutions/round15_official.json
.venv/bin/python experiments/r12_replay.py experiments/runs/r12c_*
.venv/bin/python experiments/verify_final.py
```

The verifier checks upstream hashes, checks rounds 12, 14, 15 and 40 and both controls,
runs geometric audits and regenerates the competition figure. [Paper build instructions](paper/README.md) cover
the compiled manuscript.

## Continue the research

Read [AGENTS.md](AGENTS.md), [program.md](program.md),
[RESEARCH_PLAN.md](RESEARCH_PLAN.md), [UPSTREAM.md](UPSTREAM.md)
and [solutions/SOURCES.md](solutions/SOURCES.md). The Git root is the
parent repository. Restrict edits and Git operations to this puzzle.

The [round 7](experiments/round7_report.md) results introduced smaller
contact polygons and improved the strict construction. [Round 8](experiments/round8_report.md)
jointly solved active constraints. [Round 9](experiments/round9_report.md)
tested angular choices. [Round 10](experiments/round10_report.md) and
[round 11](experiments/round11_report.md) retained the primary incumbent,
triggering the stopping rule. The strict solver improved again in round 11.
[Round 12](experiments/round12_report.md) examined signed angles,
contact changes, active constraints and angular occupancy.
Use a new run ID for replay. Historical ceiling estimates in TOP1_BRIEF.md
were withdrawn in [round 3](experiments/round3_ceiling.md).

## Submission status

The server accepted arm C of round 9 after arms B and A failed remote
validation. Subsequent formal submissions of B and A were each rejected
for overlap. The [attempt records](solutions/SOURCES.md#official-submission-on-december-20-2026)
preserve the reported pairs. Round 12 superseded C with a canonical
six-decimal search. All four final candidates passed public validation.

The server accepted the round 40 grid on December 27, 2026.
With the private environment variable
`PARADIGM_PUZZLES_API_KEY` configured, the following command checks the
verified queue and submits the best server-validated improvement.

```bash
.venv/bin/python experiments/submit_verified.py
```

It skips recorded hashes and non-improvements, respects cooldowns
and stops after one write. If the submission response is ambiguous,
reconcile the existing receipt before retrying. Never put a credential
in a command argument or a tracked file.

## Repository map

| Path | Purpose |
| --- | --- |
| `vendor/official/` | Unmodified scorer snapshot at commit `78a78626f098cd236f3a09bb2cb242f72951599d` |
| `src/semipack/` | Research package: exact clearance geometry, penalty model, compiled kernel, basin hopping, tolerance polish, lattice search, submission adapter |
| `tests/` | Regression tests for geometry, scoring parity, the pool, the tolerance target, the area cache and the rounding search; upstream tests stay under `vendor/official/tests/` |
| `solutions/` | Attributed published input, verified candidates, provenance |
| `experiments/` | Predeclarations, round reports, append-only ledger, per-run artifacts, submission records, leaderboard snapshot |
| `paper/` | English arXiv-style paper source and figures |

## Handover notes

- The pools under `experiments/runs/r2_pool_s{43,44}/pool/` hold 11,524 relaxed states (48 MB).
  Only the 150 the ranking consumed are tracked; the rest are regenerable from the seeded run
  manifests.
- The API key is never stored in this repository.  `experiments/tmp/` is gitignored scratch space.
- The [paper](paper/main.pdf) includes numerical upper bounds and a
  separate geometric lower bound. Global optimality remains open.
