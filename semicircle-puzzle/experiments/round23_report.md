# Round 23 — Joint supports across orientations

The [opening](leaderboard_r23_start.json) and [closing](leaderboard_r23_end.json)
leaderboards show the independent [round 15 file](../solutions/round15_official.json)
second among 50 at 2.948526931599013. The leading score is
2.9485269238856113 and the attributed public comparator scores
2.948526950912552 locally. All eight pilots retained the original bytes,
SHA-256 `3faebd23c6622d197451d67bc3d89936f50b5b1c1283bd00702fc69b5aed6399`.
This file is officially valid with true overlap. No submission followed.

## Findings

| Test | CPU seconds | Summed wall seconds | Outcome |
| --- | ---: | ---: | --- |
| A, support radius and replay | 45.89 | 46.27 | 232 matches to first place within 10⁻¹², 68 with positive continuous slack |
| B, projections, shared integers and calibration | 15.57 | 19.14 | Both projections kept the control. Full extension was cheaper than running both screens |
| C, ranked combinations and six pilots | 1,613.29 | 1,798.56 | 80,287 frame visits, 542,019,376 nodes, 13,271 relaxed leaves, 12 corrected passes |
| D, support strip and two pilots | 389.94 | 452.21 | 11,693 visits, 158,923,655 nodes, 3,459 relaxed leaves, 24 corrected passes |

The pilot wall budgets were 300 seconds each in C and 240 in D.
Search time excludes verification. No individual node or leaf limit
was reached in C or D. Every corrected pass failed to improve radius.
The best and median retained score were identical in each arm.
The [plan](round23.md) and [ledger](results.tsv) give the budgets and seeds.

### How informative is one published radius?

The [support experiment](runs/r23a_radius/README.md) swept 200,000 frames
of the independent bank. The incumbent was recovered at index 37611.
At a tolerance of 10⁻¹³, 19 triples matched the leading scalar versus
11 to 31 for ten nearby scalars. This tolerance misses the known
incumbent at its own score. We used the looser 10⁻¹² threshold for
search selection. The matches cannot identify the leading packing.

### Where the block test helps

Relax block C to test AB, and relax A to test BC. With center 5 free,
[AB](runs/r23b_project/AB.json) kept 477 of 696 tilt cases and BC kept
691. The first projection lost two preliminary passes at pool index 17,
which failed the full corrected screen. The projected problems select
different subsets of wall rows. A projected rejection cannot certify
nonexistence of a solution in the original geometry. The full test
took 1.09 CPU seconds versus 2.22 for the combined projections.

Fixing center 5 leaves 12 independent integer coordinates shared by both
blocks. Require both lists to contain the same assignment or keep the
case undecided if truncation prevents comparison. Of 204 tilt cases
selected by positive continuous slack in at least one tilt, AB kept 16
and BC kept 52. The [intersection](runs/r23b_join/result.json) kept
14, including unresolved cases. The full search ball of radius 0.071
had no preliminary passes. At the incumbent threshold all 12 corrected
control passes survived the joint test. The comparison changes both
the sampled frames and dimension. It does not isolate the causal
effect of fixing center 5.

### Direct search

The [corner calibration](runs/r23b_corner/result.json) recovered the
accepted file under both fits at all three radii. In C, we fitted the
moving contacts at the best fixed-wall translation, then applied the
balanced wall cuts. We priced 415,478 assignments from rounds 15, 18
and 19 including the lower of the tested flat angle penalties.
The incumbent ranked 36,446. In D the free-center search exhausted
391 selected frames. The conditional search visited 11,302 of 24,038
positions, including neighboring displacements of 5. The next test
should admit further assignments per angle and directly check the
polygon areas of preliminary passes before applying a curvature filter.

See [reproduction instructions](r23/README.md).
