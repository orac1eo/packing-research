# Round 31 — How much room does the evaluator leave?

[Opening](leaderboard_r31_start.json) and [closing](leaderboard_r31_end.json)
snapshots put the [independent submission](../solutions/round15_official.json)
second of 50, level with third at **2.948526931599013**. The leader
scored 2.9485269238856113. The public comparator scored 2.948526950912552.
No improvement was submitted. The competition file has actual geometric
overlap. The strict bounds remain 2.834 < R* ≤ 2.948680783872.

## Pair budgets and wall support

The [pinned geometry](../vendor/official/src/semicircle_packing/geometry.py)
compares each pair of inscribed polygons to an area threshold of 10⁻⁶.
Unused allowance on one pair cannot cover excess on another.
The [radius procedure](../vendor/official/src/semicircle_packing/scoring.py)
refines its initial sample with analytic farthest points. The final
containment tolerance does not subtract anything from the reported radius.

The [replay](runs/r31a_replay/result.json) measures all 105 pairs on each
of five grids. The incumbent has 30 positive areas ranging from
7.04790893 × 10⁻⁷ to 9.99905154 × 10⁻⁷. The independent enclosing radius
2.948526931599131 differs from the reported score by about 1.18 × 10⁻¹³.
Fifteen of its 90 single-coordinate unit changes pass the pair budgets.
None reduces the independently measured radius. The other four files
have zero area passes among 360 such moves. This test updates every
incident pair and reuses the unchanged areas of all other pairs.

## Joint changes

The [certificate and replay](r31b/README.md) exclude both minimum
covers and their union on all four rejected inputs within ±32 steps
per component. Hold the exterior fixed, require true containment at
the leader's radius and use the exact polygon model. Eleven of twelve
cases closed by inequalities. The last required verifying 45 distinct
poses of body 3 against fixed body 0 across 1,183 surviving assignments.
The earlier 16-step run closed all twelve. This is a conditional
exclusion. It cannot bound unrestricted changes or scorer roundoff.

## Removing the internal area margin

Let g be the norm of the derivative of intersection area with respect
to translation of one body. Raising the internal target from
0.999997 × 10⁻⁶ to 10⁻⁶ changes the normalized linear allowance by
3 × 10⁻¹² / g in length units. The sum of these increments weighted
by the fitted contact stresses is 2.878 × 10⁻¹⁰ for the displaced
reference. This is about 3.73% of the leaderboard gap. It estimates
a first-order continuous effect. The integer optimum may jump.

The [control](runs/r31c_replay/result.json) recovered the incumbent
with all four settings. The matched prefixes use the same 10,000
assignments, two tilts and cutoff 10⁻¹² below the retained score.
The approximate wall screen can admit a score equal to the incumbent.

| Internal target | Nodes | Leaves | Below leader | Area passes | CPU s |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Guarded](runs/r31c_s3101/prefix_10000.json) | 59,758,189 | 309 | 144 | 12 | 166.78 |
| [Full](runs/r31c_s3102/prefix_10000.json) | 60,016,718 | 310 | 144 | 12 | 170.30 |

All 24 passes came from index 36445. None scored below the incumbent.
The separate pilots 3103 and 3104 adjusted 24 variable contact weights
using the incumbent's positive area margins. Each weight multiplier is
the inverse square root of the margin divided by the median, with
the ratio clipped to [0.5,2] and the multipliers normalized to unit
geometric mean. These pilots used the leader's cutoff and two reference
placements. They visited 7,638 and 7,531 frames with 136 and 475
below-target leaves, respectively. All failed the area test. No
individual tree reached a limit in any of the four pilots.

| Arm | CPU s | Summed elapsed s |
| --- | ---: | ---: |
| A, pair audit and repeat | 34.97 | 35.67 |
| B, joint proofs and retries | 149.54 | 150.57 |
| C, controls and pilots | 701.14 | 714.90 |

Two setup failures in B are charged one CPU second each. The first
leaf check timed out before the cached replay closed the case. See
the [ledger](results.tsv), [declaration](round31.md) and [commands](r31/README.md).
The next hypothesis is that square-lattice rotations change the
available angle choices enough to enable new coupled center assignments.
