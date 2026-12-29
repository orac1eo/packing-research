# Round 47 B — The omitted orientation of body 8

The two independent R35 charts give the same local geometry to the
precision needed here. The [15 printed controls](../runs/r47b_controls/result.json)
all pass both incident area tests after at most three microradians of
repair. Seven controls also permit larger shifts. The closest other
body is 2 with clearance above 0.0496. The outer wall sees a radial arc.
These statements are local to the two charts.

## Two contact tests

Use body 9 as the origin. Write n for its facing direction and e for
its positive perpendicular. Let h be the projection of center 8 onto
n in millionths of a length unit, u its projection onto e in physical
units and a = 1 + u. Write t for a tangent coordinate measured from
center 8 and y for height from center 9 in millionths. Let δ be the
signed deviation of the two facing angles from opposition, reduced to
the principal interval, and d = 10⁶ tan δ.

At small δ the two flat sides require 0 ≤ y ≤ h − d t. The polygons
confine t to [−a, 1]. Integrating the positive part of h − d t on this
interval therefore bounds the area from above, in units of the
official tolerance 10⁻⁶. Shrinking both ends by 3 × 10⁻⁷ bounds the
area from below for |δ| ≤ 512 microradians. In this strip each point
has normal displacement below 533 millionths from both centers. The
shrunken rectangle thus fits in the inscribed half disk of radius
cos(π/8190) on each side. The survey checks |h| < 20 and
0.146 < a < 0.148.

For 512 microradians ≤ |δ| ≤ π/2 use t opposite in sign to δ with
0.070 ≤ |t| ≤ 0.145 and y from 0 to 15. For π/2 ≤ |δ| ≤ π use y
from 20 to 35 instead. Both rectangles lie inside the two polygons
by the same disk bounds and the two facing half planes. Each has
area 1.125 times the tolerance. This excludes the rest of the angle
circle for this contact. The two signed grids across ±π are tested
separately because a full turn is nonintegral in microradians.

When the wedge ends before t = 1 and h > 0, its upper area is
(h + a d)²/(2d) for positive d. The largest allowed h is then
approximately √(2d) − a d, maximized at d = 1/(2a²), near 23.15.
The rounded relative tilt is already close to this optimum. This
explains why changing angle 8 helps so rarely on pair (8,9).

The effect on (1,8) is different. Both arcs face the line through
their centers. Merge the two polygons' arc vertices by transverse
coordinate and integrate the positive piecewise-linear overlap
width. A transverse window of ±0.02 contains the entire unit disk
lens at the checked distances. Moving angle 8 by a few grid steps
can shift the tiny angular phase of these regular chords enough to
cross the tolerance. The [sweep](../runs/r47b_sweep/result.json)
uses a numerical buffer of 10⁻⁹ of the tolerance for this integral.
Its largest discrepancy on the 15 controls was 4.44 × 10⁻¹¹
in the same units. These are floating-point checks.

## Results

The [full 4096-vertex polygon replay](../runs/r47b_check/result.json)
resolved all 41 uncertain rows as failures. It also confirmed three
long repairs on two distinct physical keys. The
[opposite signed branch](../runs/r47b_cross/result.json) added no key.
Counts across sources overlap. Only the two contacts of body 8 are
tested in the following table.

| Source | Rows | Feasible within ±3 | Additional by wider scan |
| --- | ---: | ---: | ---: |
| R40 volume 0 | 180000 | 179644 | 0 |
| R40 volume 1 | 180000 | 179641 | 0 |
| R43 projected 0 | 308312 | 260492 | 1 |
| R43 projected 1 | 327223 | 276151 | 2 |

The six-pair linear gate at pad 0.00035 admitted all R40 rows,
including 356 and 359 infeasible rows. Conditional on the other
four gate rows passing, that pad missed no feasible two-contact
assignments on the surveyed banks. At zero pad it missed at least
25 and 30 R40 rows and 130 and 150 projected rows. The raw projected
banks include rows above the R43 price cutoff. This comparison
makes no claim about which R43 tasks were actually visited.

At body 1 angle 675425 the first repair is +15 and the last +20.
At −890422 the interval is +10 through +15. The selected +20 and
+15 maximize the smaller of the two full-polygon margins. In
[rescued.npy](../runs/r47b_check/rescued.npy) the first ten entries
are the R41 physical core and the final entry is the signed adjustment
to the nominal angle of body 8. Both keys pass all six core polygon
tests on both charts at the rounded reference values for angles
2 and 11. Pair (1,8) still overlaps by almost the official tolerance.
This is a check of core feasibility under the polygon metric only.

The [pilot](../runs/r47b_pilot/result.json) tried two charts,
two cores, six opposed tilts and residual radii 0.096 and 0.11.
All 48 trials closed without caps after 727163 total nodes and
zero leaves. The R41 shell fit uses its nominal angle and the
0.0015 fixed-pair pad. It would apply the chosen adjustment at
decoding. No new candidate was retained. Wider repair fixes a real
omission in the projected banks but offers no measured benefit
for the two main R40 banks.

## Replay

The four diagnostics used 80.154 process CPU seconds and the pilot
used 4.575 CPU seconds. Summed elapsed time was 168.957 seconds,
including 8.013 for the pilot. CPU totals exclude compiler children
and tests. Each replay command uses the archived upstream files.

```sh
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export PYTHONPATH=experiments/r47b:experiments/r46b:experiments/r45b:experiments/r44:experiments/r43:experiments/r42:experiments/r41:experiments/r40:experiments/r39:experiments/r38:experiments/r37:experiments/r36:experiments/r35:.cache/r14-geometry:experiments:experiments/r14b:experiments/r15:experiments/r17b:experiments/r28:experiments/r19:experiments/r21:experiments/r23:experiments/r24:experiments/r25:experiments/r26:experiments/r27:experiments/r29:experiments/r30
for step in angle sweep check pilot cross
do
    .venv/bin/python experiments/r47b/${step}47.py --out experiments/runs/r47b_replay_${step}
done
.venv/bin/python -I experiments/r47b/verify47.py
.venv/bin/pytest -q -p no:cacheprovider tests/test_angle47.py
.venv/bin/ruff check experiments/r47b tests/test_angle47.py
```
