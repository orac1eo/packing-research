# Round 44 — Screening for persistent changes of geometry

**Second of 52, tied with third.** The [opening](leaderboard_r44_start.json)
and [closing](leaderboard_r44_end.json) standings give 2.9485269238856113
for the leader and **2.9485269315990124** for the independent
[round 40 file](../solutions/round40_official.json), a gap of
7.7134 × 10⁻⁹. The last check was at 17:49:57 UTC on 27 December 2026.
The [accepted submission](submissions/submission_20261227T163721Z_adf79c98faff.json)
remains unchanged. No improved file qualified for submission.

| Arm | Outcome | Best retained pinned score | Measured CPU seconds |
| --- | --- | ---: | ---: |
| A | One and two radial cuts with all poses released | 2.95370973750835 | 129.91 plus two unmeasured pilots |
| B | Independent wall fans and disk starts | 2.9618341416103844 | 464.75 |
| C | Repeated templates from a pose dictionary | 2.948681137848934 | 459.13 |
| D | Diversity threshold, polygon fits and wall translation metric | 2.9485269315990124 carried forward | 691.89 |

The [19 runs](results.tsv) used 1,745.68 measured CPU seconds.
Two early runs lost their end timers. Charge each its full 300 wall
seconds separately. The [budgets](round44.md) exclude the final gate.
One final batch in 4434 overran its wall allowance by 0.42 seconds.
The [replay guide](r44/README.md) gives commands and hash checks.

## A and D. Can two cuts escape the known packings?

Take the strict round 36 witnesses as independent starts. Give each
body one of four actions, identity, reflection A, reflection B, or
B after A. Distances only depend on the relative action of each pair.
The optimizer allows a penetration deeper than 0.025 after the first
cut and requires at least one such pair. It minimizes the sum of
squared final penetrations below 0.52, fixing body 0, using at least
three labels and assigning no one label to more than 12 bodies.
The single-axis control has two labels, with at least three bodies
on each side. Neither construction requires a feasible intermediate
packing. The sampled axes and label restrictions limit the search.

| Seed | Joint axis pairs searched | Below loss cap | Distinct winning masks | Single axes |
| --- | ---: | ---: | ---: | ---: |
| [4401](runs/r44a_s4401/screen.json) | 63,232 | 62,480 | 2,181 | 256 |
| [4402](runs/r44a_s4402/screen.json) | 65,536 | 64,781 | 2,144 | 256 |

Both pilots failed at the final selection. No refined state passed
both the clearance and distance checks and the code tried to take a
minimum over an empty set. The masks and 168 trial rows survived.
The driver now records an empty outcome. The [recovery](runs/r44a_refit/result.json)
relaxed 1,002 saved starts with free poses, then used SLSQP with a
numerical clearance margin of 10⁻⁷. It printed a separate single-axis
control after expanding the centers. Its [audit](runs/r44a_refit/audit.json)
found real overlap after rounding.

For diversity we concatenated the sorted pairwise distances of disk
centers and the sorted pairwise distances of semicircle centroids.
The distance to a reference is the maximum component change. Use
the smaller distance to the two witnesses. This is invariant to
rigid motions, reflection and relabeling. Equal vectors can still
come from different configurations.

**Selection changed which local minima survived.** On the same
relaxed two-axis pool, rank by penalty radius after filtering for
distance. Use six fits from 4401 and five from 4402 at both cutoffs.

| Minimum initial distance | Fits | Final distance above 0.035 | Observed near pairs | Best numerical radius |
| ---: | ---: | ---: | ---: | ---: |
| 0.035 | 11 | 0 | 30 | 2.948680959643922 |
| [0.13](runs/r44d_distance/result.json) | 11 | 11 | 31 | 2.9537000619077594 |

At the higher cutoff the final distances were 0.16514 or 0.19932.
Two wall-labeled graph signatures occurred at pair distance 0.0001.
Both had appeared among the single-cut controls. The signatures
differ from those of both round 36 witnesses. The higher cutoff
was chosen after examining A. This is a targeted diagnostic on the
same data. It gives no independent estimate of a success probability.

[Direct polygon optimization](runs/r44d_transfer/result.json) on
the best different printed controls from A, C and B gave unrounded
radii of 2.9535266934363005, 2.954310166969808 and 2.961823162321684.
The best different two-axis fit reached 2.9535266934196143 under
the same area constraints. All four fits remained above the leader
even before rounding.

## B and C. Can we start elsewhere?

The [fresh starts](r44b/README.md) used no archived poses. In 2,251
matched steps per method, wall fans won four of eight completed
blocks. Eighteen numerical fits differed from both known graphs.
The [best print](runs/r44b_check/r44b_s4412_fan.json) trailed the
incumbent by more than 0.013.

With [repeated templates](r44c/README.md), each of 15 positions
could select any of 4,320 poses. Compared with restricting each to
its original template, initial squared penetration fell in 111 of
114 trials. The four eligible checkpoints below 2.948981 matched
known graph signatures. The [best print](runs/r44c_check4422/reuse_40.json)
used 14 templates. A [different signature](runs/r44c_refine/distinct.json)
using 10 templates scored 2.9545213139687396. Smaller finite clique
searches completed in 13 of 20 cases. Seven timed out.

## D. Can translation flexibility uncover a better grid?

We doubled the width in the two weighted free-wall directions induced
by common translation. We kept all feasibility tests fixed in the
[matched comparison](runs/r44d_matched/result.json). Across four
192-task prefixes the original metric took 2,229,169 nodes and the
wider one took 4,017,726. Both gave zero leaves. Both recovered the
same counts on relaxed historical controls. The four timed pilots
visited 64,128 tasks and 196,802,376 nodes without a complete vector
or an individual cap. The last two skipped every task visited by
the corresponding round 41 enlarged-contact pilot.

## Decision

The clean locked environment reproduced the pinned score, input hash
`adf79c98faff753ea4619ca67092d3afcc739a2d840040f868ebc24258119fc1`,
[overlap audit](runs/r44d_s4431/audit.json) and upstream checksums.
All 228 project and upstream tests passed, along with Ruff and both
round 43 certificate replays. The public McMeekin file at
2.948526950912552 supplied no starting poses. Strict bounds remain
2.834 < R* ≤ 2.948680774624.

Next, align the 31-pair layouts with the 30-pair references, identify
the bodies that change neighbors, and exchange that subset while
holding the common contacts temporarily fixed. Compare each exchange
with a freely relaxed control. Advance only layouts that retain
a different graph and close the radius gap. Manuscript updates are
paused until official first place.
