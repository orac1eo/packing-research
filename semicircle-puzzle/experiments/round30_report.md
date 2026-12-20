# Round 30 — Ranking by integer completion

The [opening snapshot](leaderboard_r29_end.json) gives a target of
2.9485269238856113. The [predeclared test](round30.md) used only
independent solutions. All runs used the round 9 B continuous reference
and the combined round 23 and 24 banks. The eight-state beam estimates
the cost of completing 31 integer variables. Its output orders the
search. It cannot reject any configuration. See [commands and formula](r30/README.md).

## Retrospective test

[All five anchors](runs/r30c_history/result.json) that produced recorded
improvements in round 15 ranked higher under the new score. Positions
below start at one in a bank of 535,947. The trials process each group
of 12,000 in angular order to reuse factorizations. Position 61 does
not mean the accepted solution will be visited on the 61st trial.

| Round 15 anchor | Continuous position | Integer position |
| ---: | ---: | ---: |
| 4920 | 5,232 | 1,626 |
| 17192 | 18,342 | 2,744 |
| 25523 | 24,796 | 490 |
| 37611 (accepted) | 36,842 | 61 |
| 53307 | 56,774 | 930 |

All five settings [recovered the incumbent](runs/r30c_control/result.json)
when its assignment was supplied at a relaxed target. The reference
and control are known, so this test is retrospective. Scoring and
sorting the bank cost approximately 268.2 CPU seconds plus 0.18 for
the shape diagnostic. After writing all three arrays, the original
run failed to serialize a NumPy integer in the summary. We converted
the length to a native integer and recovered both schedules exactly
from the saved scores. The [recovery record](runs/r30a_rank/result.json)
includes hashes, the timing estimate and the last CPU checkpoint.

## Matched test at the leading radius

The two schedules share 5,108 of their first 12,000 assignments.
Both pilots used the reference displacement (450,110), residual radius
0.078 and both relative tilts. Their first full blocks give a comparison
at fixed work in frames. The sorting time is separate.

| Schedule | Nodes | Leaves | Smaller radius | Area passes | CPU s |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Continuous](runs/r30c_s3011/prefix_12000.json) | 67,010,503 | 234 | 164 | 0 | 121.37 |
| [Integer](runs/r30b_s3001/prefix_12000.json) | 65,876,485 | 225 | 144 | 0 | 117.81 |

The ranking improvement on old solutions did not predict discovery
at a lower radius. Both searches returned zero feasible leaves. This
does not establish that the two orderings have equal success rates.

## All five pilots

| Seed | Frames | Leaves | Below target | CPU s | Wall s | Violating pairs on saved rejection |
| ---: | ---: | ---: | ---: | ---: | ---: | --- |
| [3001](runs/r30b_s3001/search.json) | 17,288 | 229 | 146 | 172.75 | 179.41 | 3–13, 3–14, 7–13, 12–13 |
| [3002](runs/r30b_s3002/search.json) | 8,882 | 178 | 124 | 174.53 | 179.61 | Same file as 3001 |
| [3003](runs/r30b_s3003/search.json) | 14,971 | 593 | 284 | 174.24 | 179.57 | 3–13, 7–13, 10–13 |
| [3004](runs/r30b_s3004/search.json) | 17,631 | 531 | 350 | 173.78 | 179.34 | 3–13, 3–14, 7–13, 12–13, 13–14 |
| [3011](runs/r30c_s3011/search.json) | 17,050 | 250 | 164 | 173.93 | 179.91 | 0–7, 7–12, 12–13, 13–14 |

The pilots visited 516,867,635 nodes across 75,822 frames. No node
or output cap fired. Counts include repetitions. All 1,068 below-target
leaves failed the area screen. For each pilot we retained the below-target
leaf of smallest maximum area and checked it with the pinned scorer.
The five files have four distinct hashes. Pilot 3003 reproduced the
round 28 file 2801. The smallest maximum area in these trials was
approximately 1.00101615 × 10⁻⁶ in 3004. Its enclosing radius
2.948526922065466 is not a valid score. The positive controls and
historical diagnostic together used another 0.93 CPU seconds.

## A necessary condition on which bodies to release

A change to a fixed subset of poses leaves every pair outside the
subset unchanged. Any subset intended to repair each of the four
distinct files must therefore cover the union of the listed edges.
The three disjoint edges 0–7, 3–14 and 12–13 force at least three
bodies. A three-body cover must include 13 because it has five
neighbors. It must then include 7 to cover 7–12 as well as 0–7,
leaving the choice of 3 or 14. Both **{3,7,13}** and **{7,13,14}**
cover the union. The lower bound is for a common set of free variables.
It does not require three moves on every individual file or guarantee
that any repair exists. The next test should free each triple, then
their union, while checking all contacts with the frozen exterior.

## Decision

The [closing snapshot](leaderboard_r30_end.json) still places the
independent [accepted file](../solutions/round15_official.json) second
of 50 with the same score as third. All pilots retained SHA-256
`3faebd23c6622d197451d67bc3d89936f50b5b1c1283bd00702fc69b5aed6399`
at **2.948526931599013**. The public comparator scored 2.948526950912552.
The accepted file has true overlap. The strict bounds remain
2.834 < R* ≤ 2.948680783872. Two rounds without improvement close
this stage. No duplicate submission was sent.
