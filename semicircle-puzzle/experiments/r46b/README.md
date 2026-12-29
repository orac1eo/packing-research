# Round 46 B — Which triples support a printed optimum?

Use the two independent R35 branches and the 15 printed controls in
[R45 B](../r45b/README.md). No competing coordinates enter this experiment.
The numerical threshold is 2.9485269238856113. All search lengths below
are in grid steps of 0.000001 except the stated radius bands.

## Local geometry

In the frame attached to body 1 take its two diameter endpoints and
centers 0, 2, 4, 5, 6, 7, 8, 11, 12 in that order. Rows 0, 1, 3, 8,
9 are fixed by the core. An endpoint has distance R at contact and
a center R minus one physical unit. The omitted disks have over 0.22
physical units of slack. The nine radial facing products exceed 0.71
while body 1 faces inward. The nearest pair of normals to antipodal
still differs by 0.089 radians or more. Center shifts of 32 steps and
component perturbations up to 1600 steps change each normal by at most
0.0012 radians at these reference distances. Small signed angle changes
of 1600 microradians preserve the facing signs.

The three active normals must positively span the plane. This leaves
55 of the 165 triangles on each branch, including 20 with two fixed
rows and 35 with one. No all-free or all-fixed triangle survives.
[Direct reconstruction](../runs/r46b_supports/result.json) rechecked
the pinned scores. Eight controls use two fixed rows, seven use one.
Their center shifts are below 0.664 steps and each supporting center
is within 210 steps per component of its reference.

## Density by support

Write the five fixed inequalities as N t <= h and the remaining weighted
slack as S = b + c dot t. Increasing the trial radius by one step increases
each h by one and b by the sum of the six free wall weights. The R45
linear shell and two quadratic modes give volume proportional to the
positive part of S to power 30 at fixed translation. For a balanced
triangle form D, the absolute determinant of its three augmented rows
(N_i,1) times the product of the active free wall weights. Changing
variables from the active free slacks to radius and the remaining
translation coordinates gives this determinant. Each fixed binding
equation divides by its normal Jacobian. Removing one or two slack
coordinates from the simplex lowers the exponent by one or two.
After removing the common volume factor and a factor 30 the terms are

* Two fixed supports give D times positive S to power 29 at their
  feasible vertex divided by the absolute determinant of the fixed pair.
* One fixed support gives 29 D times the edge integral of positive S to
  power 28 divided by the normal length. Integrate by endpoint powers.

The [partition](../runs/r46b_partition/result.json) matches finite
differences of R45 volume within 2.5e-9 relative on the first 4096 cores
of each bank. All actual control triangles rank in the first 13 at
their own radii. With tilt zero across both 180000-row banks the two-fixed
class gets only 38.67% and 38.75% of the estimated density. The earlier
[R23 inverse](../r23/radius.cpp) used centers 2 and 11 with center 5.
This one triangle has 3.49% and 2.53% of current predicted density.

## Discrete sweep

Intersect the first two support circles at both band endpoints and keep
the branch near the reference center. Scan integer coordinates on the
third circle within 256 steps per component, solving for its larger
normal component. Interpolate the radius root, recompute the center and
check all five fixed walls and positive balance. For one fixed wall,
first enumerate a free center in the annulus allowed by the center cap.
[Both nested and direct sweeps](../runs/r46b_double/result.json)
recover 15/15 actual supporting grids given only the core, the support
labels and a band of plus or minus 2e-12 around the known score.
The expected grid is used for counting recoveries alone.

All 360000 cores admit two-fixed hits in the 5e-9 band below threshold
with a 32-step center cap. Tightening the band to 2e-10 leaves 119109
and 119246. This does **not** justify pruning. With a 0.75-step cap,
63 of 144 sampled cores lacked narrow two-fixed hits but only four
also lacked one-fixed hits. The median one-fixed count was 925.
[Independent projection](../runs/r46b_closest_fixed/result.json)
showed all four require 0.807 to 0.885 steps from fixed walls alone.
These are bounded floating point scans. Pair contacts, the remaining
shell and official feasibility remain untested by a support hit.

[Ranking](../runs/r46b_rank/result.json) replaces each two-fixed density
by that density times the summed Gaussian tangent likelihood of integer
hits times the free barycentric weight divided by band width. Variance
uses the two weak modes, plus one step squared. The one-fixed part stays
continuous. Narrow bands replaced 1444 and 1434 of the first 10000.
The saved schedules contain 25000 tilt-zero task IDs per bank and band,
excluding the respective R45 D visits only.

[Matched replay](../runs/r46b_ablate/result.json) at each control score
plus 2e-12 and known tilt used 8192 rows including the control.
The narrow correction improved all eight two-fixed ranks, median
769 to 543, and only two of seven one-fixed ranks, median 597 to 676.
The broad correction improved none of the eight. Related controls
and known radii limit extrapolation. Use narrow ordering as a
diversification option. No new packing was retained.

## Reproduction

From the puzzle root with archived inputs present, run the following.
Each script reads its recorded upstream runs. Supply fresh output names.

```sh
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export PYTHONPATH=experiments/r46b:experiments/r45b:experiments/r44:experiments/r43:experiments/r42:experiments/r41:experiments/r40:experiments/r39:experiments/r38:experiments/r37:experiments/r36:experiments/r35:.cache/r14-geometry:experiments:experiments/r14b:experiments/r15:experiments/r17b:experiments/r28:experiments/r19:experiments/r21:experiments/r23:experiments/r24:experiments/r25:experiments/r26:experiments/r27:experiments/r29:experiments/r30
for step in support partition arc rank double ablate closest
do
    .venv/bin/python experiments/r46b/${step}46.py --out experiments/runs/r46b_replay_${step}
done
.venv/bin/python -I experiments/r46b/verify46.py
.venv/bin/pytest -q -p no:cacheprovider tests/test_support46.py
```

Eight recorded runs used 222.250 process CPU seconds and 334.117 summed
elapsed seconds including a repeat after the dictionary syntax lint fix.
The original source is preserved as closest46.original.txt. The verifier
checks both records for equality. The initial scoring pass exceeded its
42-second sub-budget at 97.778 CPU seconds. The combined arm stayed within
650 seconds. Process times exclude child compiler time and test overhead.
