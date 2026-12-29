# Round 49 C — One fixed support and two free integer centers

## Recovering the geometry

A physical core fixes two endpoint walls of body 1 and the radial walls
of bodies 2, 8 and 11. The other six radial centers have integer positions
relative to body 1. The [R46 analysis](../r46b/README.md) identified
35 positive support triples with one fixed and two free centers on each
chart. R48 covered the complementary two-fixed class.

The [proposal scan](../runs/r49c_supports/result.json) uses the R46
intersection loop and records each accepted pair of integer centers,
the supporting radius and the circle center. Each free center stays
within 256 steps per coordinate of the rotated reference and the
circle center moves at most 0.8 steps. The band extends 3.5 × 10⁻¹⁰
below 2.9485269238856113. The scan began at the first R40 volume
row on each branch and reached 537 of the planned 720 cores on each
before its wall cutoff. It found 973724 and 968380 geometrically
admissible support pairs. Admission only checks support geometry.

## Ranking correlated tangent displacements

Write S for the weighted slack available at the particular support
radius and center. Two free wall slacks vanish. The other 28 slacks
and two quadratic modes suggest a density proportional to S²⁸ for
these sections. Use the tangent response matrix from R46 and predict
both offsets with equal slack on these 28 rows. Retain all covariance
terms between the two tangent displacements. If A contains the two
response rows restricted to the remaining 28 contact columns and
centered by row and B contains the two weak-mode columns, use

    C = S² A Aᵀ / 870 + S B Bᵀ / 58 + 0.25 I.

The first two terms approximate the variance from uniform simplex
slacks and the two modes. The last term allows half a step of model
error in each direction. For centered tangent error d and free wall
weights wᵢ and wⱼ, the heuristic log score is

    28 log S + log(wᵢ wⱼ) − (log det C + dᵀ C⁻¹ d) / 2.

Test relative tilts 0, 1 and 2. Keep at most 1024 proposals per
core and the best 80000 on each branch. Columns are the R40 bank
index, tilt, three wall rows with the fixed one first, two ordered
integer center pairs, radius and two circle center coordinates in
millionths, score, slack and squared Mahalanobis distance.

[Replay at the controls' own scores](../runs/r49c_supports/controls.json)
used an upper endpoint 2 × 10⁻¹² above the pinned score and the
same bandwidth. All seven actual support pairs and tilts were
found using the core alone. Ordered by archive entry, their ranks
among all proposed combinations for that core were 5, 1, 22, 39,
7, 1 and 1. The weakest was 39 of 7572. These are within-core ranks
of related historical controls with the target known in advance.

## Conditional completion

Remove the four locked position columns from the R41 lift. Use
the prescribed circle center in the reference gauge. Retain the
30 pair constraints and enforce five tangent half planes on each
of the four free radial walls. As in R48 the temporary native
kernel specializes the R41 dimension and row counts. Contact
curvature and the residual cutoff remain approximations.
[Control comparisons](../runs/r49c_control/result.json) use the
same two radii as R48. The 31-variable comparison allows a radius
10⁻⁹ above the measured control radius. Matching the printed
shell ignores a common translation and the separate angle of body 8.

| Window | Full nodes | Conditional nodes | Full recovery | Conditional recovery |
| --- | ---: | ---: | ---: | ---: |
| 0.071 | 22409 | 1815 | 6 of 7 | 6 of 7 |
| 0.085 | 194825 | 6592 | 7 of 7 | 7 of 7 |

No control hit its node or leaf cap. The largest residual required
under a partial offset of 15 was 0.071732 or less at the control
factorizations. The 29.55-fold node reduction at 0.085 compares one
known support pair with an unconstrained core. Ranking and solving
many candidate pairs for the same core costs extra work.

The [pilot](../runs/r49c_pilot/result.json) groups each 2304-row
rank block by the pair of free walls and printed orientation,
alternating branches. It uses a residual radius of 0.097, partial
norm offset 15, and a 135000 node limit. The visited array records
branch, zero-based rank, nodes and leaves. The sweep is bounded
by time, proposal coverage and heuristic cuts.

## Measured outcome

The pilot visited 24160 ranked sections from 527 distinct cores on
chart 0 and 23040 from 525 cores on chart 1. It closed 3183292 nodes
with zero leaves and zero caps. No candidate was retained. The scan
and the pilot cover only part of the proposed search space.

| Run | Process CPU seconds | Elapsed seconds |
| --- | ---: | ---: |
| Proposal and support control recovery | 197.305 | 345.520 |
| Shell control comparison | 3.321 | 61.783 |
| Pilot | 233.613 | 323.282 |
| Total from unrounded measurements | 434.238 | 730.584 |

Independent checks of all 160000 saved triangles gave maximum
support residuals of 1.211 × 10⁻⁸ and 1.165 × 10⁻⁸ grid steps.
Both recorded visitation sequences agreed with the deterministic
ordering up to their time cutoffs. Four focused tests passed.

## Replay

From the puzzle root with the archived upstream inputs, run the
following commands with fresh output names. Hardware speed can alter
the number of sampled cores and visited ranks.

```sh
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export PYTHONPATH=experiments/r49c:experiments/r48b:experiments/r46b:experiments/r45b:experiments/r44:experiments/r43:experiments/r42:experiments/r41:experiments/r40:experiments/r39:experiments/r38:experiments/r37:experiments/r36:experiments/r35:.cache/r14-geometry:experiments:experiments/r14b:experiments/r15:experiments/r17b:experiments/r28:experiments/r19:experiments/r21:experiments/r23:experiments/r24:experiments/r25:experiments/r26:experiments/r27:experiments/r29:experiments/r30
for step in support control pilot
do
    .venv/bin/python experiments/r49c/${step}49.py --out experiments/runs/r49c_replay_${step}
done
.venv/bin/python experiments/r49c/verify49.py
.venv/bin/pytest -q -p no:cacheprovider tests/test_support49.py
.venv/bin/ruff check experiments/r49c tests/test_support49.py
```

The verifier checks manifest inputs, sorted ranks, exact integer
coordinates and the recorded traversal prefix for each chart. It
independently reconstructs all saved support triangles from the five
fixed points and two proposed points, checks the enclosing inequalities,
and checks positive balance by oriented cross products. Its support
error threshold is 2 × 10⁻⁷ of one grid step. Compiling and checking
the native search uses a C++17 compiler. The single-worker CPU figures
exclude compiler children and test overhead.
