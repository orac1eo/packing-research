# Round 20 — Larger coordinated changes of four centers

[Declaration](round20.md) · [Implementation and reproduction](r20/README.md) · [Ledger](results.tsv)

## What the old window missed

The round 19 inverse derivative predicted that moving three centers
together can preserve a low linear cost. We tested the region near
the direction associated with the (1,11) slack and excluded every
tuple inside the old two-step center window. The cheap tuples below
0.15 confirmed the first hypothesis. Their linear costs omit most
of the remaining constraints, so the test cannot establish feasibility.

The [bank](runs/r20a_tube/result.json) contains one option at each
of 15,453 orientations. Of these, 1,616 angles also occur in round
15, with different relative centers. The other 13,837 angles were
absent from that list. The lowest price was 0.08280997801405915.
There were 17 prices below 0.10, 273 below 0.12, 2,246 below 0.14
and 5,164 below 0.15.

| Largest absolute offset in grid units | 3 | 4 | 5 | 6 | 7 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Tuples | 10,983 | 3,366 | 910 | 179 | 15 |

The [price regression](../tests/test_r20.py) checked the entire
saved list against a direct translation optimization. Tests also
compare the original and extended coordinate maps on the old winner.

## Integer search

B used three relative angles per orientation. C returned to the
original list with a fourth relative angle. Their settings and
lists differ, so the counts do not measure the causal effect of
adding a tilt. Each pilot has a 300-second wall budget. A ran
six threads and every pilot used one. Wall seconds below are summed
across pilots. Builds and final checks are separate.

| Arm | CPU s | Wall s | Orientations | Nodes | Relaxed leaves | After screening |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| A, extended profile | 366.40 | 62.45 | 6,283,185 | — | — | 15,453 tuples |
| B, outer offsets | 584.06 | 587.36 | 15,453 | 571,177,298 | 1,293 | 0 |
| C, fourth tilt | 595.82 | 599.00 | 94,036 | 126,024,775 | 230 | 0 |

All four B workers finished their entire lists. C stopped on elapsed
time. No processed frame encountered a node or output limit. Both
searches retained the original file. Neither outcome proves that the
omitted regions have no feasible improvement. The linear block excludes
most of the geometric constraints and the later corrections use
heuristic screens.

## Result and checks

The [opening](leaderboard_r19_end.json) and [closing](leaderboard_r20_end.json)
leaderboards put our independently generated [round 15
candidate](../solutions/round15_official.json) at **2 of 50** on
December 20, 2026, with the same score as third. Our radius
2.948526931599013 was 7.7134017 × 10⁻⁹ above first place and
1.9313539 × 10⁻⁸ below the published control's pinned radius.
The only continuous input was the independent round 9 B state with
the round 17 restoration. The retained file has SHA-256
`3faebd23c6622d197451d67bc3d89936f50b5b1c1283bd00702fc69b5aed6399`.
The fresh locked environment reproduced the pinned validation and
the previously recorded server score. The [audit](round15_validation.json)
still detects true overlap. No improved file was available for submission.

All 136 project and upstream tests passed with the optional geometry
dependency. Ruff passed. Two consecutive rounds returned the incumbent.
A new stage should directly enumerate competing enclosing-circle support
sets and solve the interior positions conditional on their remaining
radius allowance. This could avoid spending time on alternative interiors
that keep the same three supporting centers.
