# Round 12 — Sixth place and a smaller certified interval

On 20 December 2026, the [official submission](submissions/submission_20261220T112539Z_2d9bc4db9654.json)
returned **2.9485271135723607**. The [11:26 UTC leaderboard](leaderboard_r12_end.json)
matches the receipt by score and creation time at **6 of 50**, up from
[9 of 50](leaderboard_r12_start.json). The score improved by 1.53490e-7,
closing 44.73% of the gap to the leader. The remaining gaps to fifth,
first and the attributed public file are 3.68733e-9, 1.89687e-7 and
1.62660e-7 respectively. Only the best of the four validated files was submitted.

The strict minimum radius lies in **(2.7766, 2.948680783872]**. The
interval has width 0.172080783872. The competition entry has genuine
overlap and cannot furnish an upper bound for this interval.

## Design and decisions

The [predeclaration](round12.md) fixed the four investigations. Nine
computational studies are in [results.tsv](results.tsv). D was an
analytic derivation with an independent arithmetic check.

| Arm | Observation | Decision |
| --- | --- | --- |
| A | Signed angle reduction and rounding matched three calibration files and 18 held-out files | Keep the prediction, request the official verdict before submission |
| B1 | No distinct competitive graph in either seed | Discard both changes and archive all trials |
| B2 | One strict grid improvement and a tighter continuous certificate | Keep both decimal witnesses |
| C | All four best files replayed byte for byte and matched server validation | Keep the four experiments, submit the lowest radius once |
| D | No more than 11 pieces can cover the outer shell at the higher rate | Raise the lower bound from 2.7708 to 2.7766 |

## A. Disagreement between local and remote checks

The frozen evaluator first receives six-decimal coordinates. The fitted
rule replaces only the serialized angle by `round(math.remainder(theta, math.tau), 6)`.
Removing full turns preserves a real half disk. Rounding after the
reduction changes its normal by up to half a microradian. This explains
why the previous multi-turn representations could look feasible locally.

Of [24 models](runs/r12a_calibration/result.json), only this rule matched
the eight pair occurrences in the round 9 A and B rejections and the
clean result for C. Vertex counts, single precision, alternate decimal
roundings, a positive angle range and the dense geometric test all missed
pairs. The calibration used 2.49 CPU seconds. The strict first-round
score discrepancy also disappears, with predicted and recorded scores
of 2.948692617913918.

We [froze the predictions](runs/r12a_holdout/before_requests.json) before
sending twelve archived files and six turn perturbations of C. Each file
had a different hash, and several came from related configurations.
The [public verdicts](runs/r12a_holdout/checks.jsonl) gave the following
[errors](runs/r12a_holdout/result.json).

| Model | Wrong file verdicts | Total pair symmetric difference | Score errors above 1e-10 among joint passes |
| --- | ---: | ---: | ---: |
| Frozen local | 11/18 | 42 | 2/7 |
| Signed angle | 0/18 | 0 | 0/11 |

All eleven signed predictions agreed exactly with parsed server scores.
This holdout used 27.76 seconds for predictions and 50.37 seconds for
remote checks including spacing, with 27.94 CPU seconds combined.
The rule is empirical. A server update or an untested rounding boundary
could change the outcome. Across A and C we used 22 public validations
of a budget of 60, plus the authenticated pre-submission check.

`semipack validate` preserves the pinned stdout and exit status. When
angles change, stderr shows the signed prediction. `semipack preflight`
reports the hash, changed indices, both local verdicts and optional
public validation. With `--online` an unavailable service is an error.
A successful preflight requires a pinned pass and a pass from the selected
decision source. The submission queue still requires a live server check.

## B. Strict geometry

| Pilot | Seed | Work | Wall s | CPU s | Valid pinned radius |
| --- | ---: | ---: | ---: | ---: | ---: |
| [B1](runs/r12b1_s1201) | 1201 | 4,807 disruptions, 418 polishes | 478.05 | 472.66 | 2.9486813439337256 |
| [B1](runs/r12b1_s1202) | 1202 | 4,663 disruptions, 429 polishes | 478.01 | 472.29 | 2.9486813439337256 |
| [B2](runs/r12b2_strict) | 1203 | 2,576,128 phases | 479.81 | 477.21 | 2.9486813311765308 |

B1 opened all 9,498 targeted positive-margin edges beyond 0.025 during
perturbation. After release 810 positive-clearance polishes fell below
2.9495, and 22 others reached the weaker 2.95234101 basin. The two
reported files are the unchanged round 11 incumbent. Each run includes
compressed trial records and restoration instructions in `trial_analysis.json`.

B2 refined the independent round 7 continuous state and searched
32-choice assignments globally and near the previous best phase. Neither
polished-state lattice search found a feasible assignment. On the original
state nine assignments passed the screen. The single improvement came
from global phase 394990. Its 11 nonprincipal angles are part of this
geometric witness. The [canonical rewrite](runs/r12b2_strict/canonical_comparison.json)
changes minimum clearance to -4.98970e-7 while preserving the pinned score.

The [rational checker](r12_certificate.py) verifies containment and 105
strict separators for each printed file. The [continuous witness](../solutions/round12_continuous.json)
uses the first polished state at the origin. Its certified radius is at most
2.948680783872 with minimum gap at least 4.999590e-9. Its decimals are
used verbatim. The [six-decimal witness](../solutions/round12_strict.json)
fits at 2.948681331177 with minimum gap at least 5.621997e-9. The
certificates use rational Taylor enclosures and integer square roots.
They certify these files only, independently of the numerical optimizer.

## C. Competition search

Starting from the independent round 9 B continuous state, we allowed
27 neighboring grid poses per body, restricted angles to the interior
of the principal interval and used a polygon target of 9.99997e-7.
The first block included historical phases and nearby samples.
Subsequent blocks used reproducible random translation and rotation.
We varied the wall ceiling, then estimated the benefit of moving the
circle center by enumerating balancing triples of wall normals. See
[the paper](../paper/round12.tex) for the dual problem.

| Ceiling in microunits | Seed | Phases | Assignments | Wall s | CPU s | Pinned and public radius |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.76 | 1211 | 11,288,576 | 233 | 480.05 | 463.29 | [2.9485271407930402](runs/r12c_tight_s1211/server_validation.json) |
| 0.76 | 1212 | 11,624,448 | 245 | 480.23 | 471.68 | [2.948527125848013](runs/r12c_tight_s1212/server_validation.json) |
| 1.04 | 1211 | 8,167,424 | 282,332 | 480.13 | 471.75 | [2.9485271258480132](runs/r12c_wide_s1211/server_validation.json) |
| 1.04 | 1212 | 8,110,080 | 282,341 | 480.39 | 473.68 | [2.9485271135723607](runs/r12c_wide_s1212/server_validation.json) |

The four pilots tested 39,190,528 phases. All 23 improved checkpoints
passed the frozen CLI and a separate geometric audit. The winning
[phase 2215945](runs/r12c_wide_s1212/server_validation.json) has zero
changed angles. Its largest pinned polygon area is 9.999358888853452e-7.
The [independent audit](runs/r12c_wide_s1212/audit.json) estimates the
largest true intersection in [1.0016175e-6, 1.0016280e-6]. The 30 active
pairs comprise six arc-arc, twenty mixed and four flat-flat contacts.
The two middle scores come from equivalent translations. They provide
no evidence of two distinct topologies.

The seven search pilots consumed 3302.56 CPU seconds and 3356.67
summed wall seconds, excluding diagnostics, audits and API calls.
Each used one numerical thread. Wall times overlap. The 480-second
stop was checked between blocks, so the final block added up to 0.395
seconds. The two wider trials admitted more assignments at the cost
of phase throughput. Two seeds do not establish general superiority.

## D. Lower bound

The [derivation](r12_bound.md) uses an annulus of squared width 1/2.
With `B = (2/3)(0.5/(R-1))^(3/2)`, each piece covers at most 0.650 B
in the annulus. All but at most eleven cover at most 0.500 B. Otherwise
twelve pieces would each occupy 0.5252 radians throughout a common
radial band of width 0.002. The resulting pair area exceeds even the
66 polygon allowances for those twelve pieces. The bound holds for
disjoint interiors and for an idealized exact-area polygon test.
Floating-point server decisions are outside the theorem. The
[arithmetic check](r12_bound_check.py) verifies the rational estimates.

## Reproduction and next hypothesis

Run from the puzzle directory. The archived replay is offline. The last
two commands are optional full searches with fresh run identifiers.

```bash
uv sync --locked --cache-dir .cache/uv
.venv/bin/pytest -q tests vendor/official/tests
.venv/bin/ruff check src tests experiments/*.py
python3 -I experiments/r12_bound_check.py
python3 -I experiments/r12_certificate.py
.venv/bin/python experiments/r12_replay.py experiments/runs/r12c_*
.venv/bin/python experiments/verify_final.py
.venv/bin/semipack preflight solutions/round12_official.json
.venv/bin/python experiments/r12_strict.py --run-id replay12b
.venv/bin/python experiments/r12_search.py 1212 wide --run-id replay12c
```

The locked clean environment passed 106 tests including upstream tests.
The pinned file hashes, exact scores and dense audits are in
[round12_validation.json](round12_validation.json). The queue contained
no further improvement after submission.

For the next competition experiment, test several assignments per phase
near the winning wall triples against the single-assignment control on
identical phases. For strict geometry, combine occupancy constraints on
several inner circles, accounting for the same piece across radii. No
further search round was started.
