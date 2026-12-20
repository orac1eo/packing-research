# Round 17 C — Relative translations at fixed angle differences

The round 15 file has **no assignment within three steps of each of its
45 printed coordinates** satisfying both idealized polygon area at most
10⁻⁶ on every pair and actual half-disk containment at radius
2.94852693159900 or less. Two implementations eliminated the 7⁴⁵
assignments in 80,019 nodes. At 2.948526931600 the relaxation admits a
witness, reached in 80 nodes by the second implementation. This positive
control concerns necessary conditions only. The numerical scorer and the
server use floating-point computations. No bound on their roundoff or
validity near a cutoff follows. The round 15 file has genuine overlap.

## Reproduction

From the puzzle root with the project environment and a C++17 compiler,
rebuild the integer rows from the stored proposed cuts and verify all
overlap bounds. The second program uses a distinct integer search.
The final command regenerates the proposed cuts in a fresh directory.

```sh
export OPENBLAS_NUM_THREADS=1 PYTHONPATH=experiments
.venv/bin/python experiments/r17c/proof.py
.venv/bin/python experiments/r17c/check.py 3
.venv/bin/pytest -q tests/test_r17c.py
.venv/bin/python experiments/r17c/proof.py --generate 3 --directory experiments/runs/repeat17c
```

The [input](../../solutions/round15_official.json) is independent of
public coordinates. The rounding unit U is 10⁶ and the integer
coefficient scale F is 10⁹. Shape indices start at zero.

## Pair inequalities

Each ideal polygon is the convex hull of 4096 points equally spaced
on the semicircular arc including its endpoints. Orientations are the
decimal angles in radians. For a pair write p for the original center
difference in microunits, u for its change and hᵢ, hⱼ for integer angle
changes in microradians. Each of the 30 rows has the form

    n · u + c hᵢ + e hⱼ ≤ b

with integer coefficients and ‖n‖ ≤ 1.01 F. The derivative and numerical
intersections only suggest candidate coefficients and interesting arc
indices. Verification uses rational arithmetic on the selected vertices.
Let J be a positive quarter turn, d = hᵢ − hⱼ, and

    v = R(−hⱼ/U) (p + u) − p.

Undoing the rotation of j leaves just d to enumerate. In the width K
box, ‖u‖ ≤ 2√2 K and ‖p‖ ≤ 2U. The rotation remainder bound
‖R(t) − I − tJ‖ ≤ t²/2 and ‖R(t) − I‖ ≤ |t| give

    ‖v − u + hⱼ Jp/U‖ ≤ (1 + 2√2) K²/U.

Thus any violation belongs to the following rectangle in orthogonal
coordinates, with the error rounded upward in the implementation.

    n · v ≥ b − c d − ceil(K |n · Jp/U + c + e| + 5 F K²/U)
    |n · v|, |Jn · v| ≤ 6 F K

Indeed ‖v‖ ≤ (2 + 2√2) K. Each of the 4K+1 possible d values gives
at most four corners to check. The code expands each side by one
integer projection unit and rounds the corners to the S lattice with
S = 10²⁶ in original length units. The shift in either projection is
bounded by √2 × 1.01 F U / S < 1. Consequently the convex hull of the
rounded corners still covers the rectangle. In every linear direction
the corner having matching coordinate signs reaches at least the
corresponding support value.

For fixed d, if two translations yield intersections A and B then the
intersection at interpolation parameter t contains (1−t)A+tB by
convexity. The planar Brunn–Minkowski inequality shows that area
exceeding the threshold at both ends implies the same in between.
Repeated interpolation extends this to the convex hull. This proves
the necessary row whenever all corners have certified area above 10⁻⁶.

## Rational area checks

The Taylor bounds from [round 12](../r12_certificate.py) give initial
directions and the rotation of π/4095. The 39-place decimal for π
in geometry.py differs by less than 10⁻³⁸. This can also be checked
using 32 terms of the alternating arctangent series in
π = 16 atan(1/5) − 4 atan(1/239). Each initial direction and the
rotation multiplier have Euclidean error below 3/S after truncation.
Each recurrence step multiplies by this approximate unit complex
number, then rounds each component down with norm error at most √2/S.
The error after 4095 steps is less than 30000/S by the recurrence
E' ≤ (1 + 3/S) E + 5/S. The verifier moves each approximate vertex
10⁻¹⁶ of the way toward half the normal of the semicircle, then rounds
again. The exact half-normal has distance at least 0.49 from every
supporting edge since arc edges are at distance cos(π/8190) from the
center. The exact convex combination therefore has margin at least
4.9 × 10⁻¹⁷. The total approximation error is below 4 × 10⁻²².
All selected points belong to the true polygon. Their cyclic order is
strictly convex since any three original vertices on the arc have
oriented double area at least 4 sin²(π/8190) sin(π/4095) > 4 × 10⁻¹⁰,
and moving each vertex by less than 2 × 10⁻¹⁶ changes that determinant
by less than 2 × 10⁻¹⁵.

The two reduced convex polygons include both endpoints and an arc
midpoint. Clipping uses homogeneous integer coordinates (x,y,z)
representing (x/z,y/z) in S units. For an edge crossing with opposite
signed unnormalized distances, each endpoint is multiplied by the
absolute distance of the other and the two triples added. This is the
line intersection, normalized by the integer gcd. The signed shoelace
terms are individually rounded down. The smallest K = 3 corner area
lower bound exceeded 1.0000019 × 10⁻⁶.

## Wall and integer checks

Reuse the eleven rational support directions of round 16. Each angle
has a certified contribution to its wall projection. Take the slope
between the extreme angles rounded down, then choose the smallest
intercept needed to bound all angles from below. The resulting affine
expression stays below the actual support for every permitted pose.
Balanced triples eliminate the unknown circle center. After dividing
by the normal scale and sum of triple weights, coefficients are rounded
to the nearest unit at scale F. We add 3K units per participating body
on the right to cover coefficient rounding and round the bound upwards.

Every inequality is a sum of projections, one per body. The row minimum
is the sum of each body's least projection in its domain. If it exceeds
the right side the branch closes. Otherwise delete an option whenever
its excess above that body's minimum exceeds the remaining slack.
All occurrences of angle 8 have zero coefficient, including the curved
wall, so one representative suffices. The geometric certificates still
check its entire angular range. At a fixed point bisect the smallest
nonsingleton domain in lexicographic order. Signed 64-bit arithmetic is
ample for the stored rows, each involving at most three bodies with
component magnitudes ≤ 4 and coefficients below 10¹⁵.

[branch.cpp](branch.cpp) walks sorted projection lists in place.
[recheck.cpp](recheck.cpp) precomputes prefix masks at every distinct
projection and finds minima by binary search. Both use the same checked
pair and wall rows. The latter revisits only constraints incident to
changed domains and explores the opposite half of each split first.

## Calibration and failures

[Calibration](../runs/r17c_support/calibration.txt) used approximate
rows with no claim of exclusion. The first two pilots admitted spurious
translations from rounding the active wall. Enforcing exact translation
balance on this row in calibration closed width 3, and binary splitting
reduced its count from 260,934 to 80,031. Larger pilots hit the 15-second
limits. The final method bounds all rounding errors explicitly.
The first width 3 proof generation failed after 15.53 wall seconds
while serializing a NumPy index. The [error log](../runs/r17c_support/k3/error.log)
is preserved. The retry uses native integers and always includes an arc
midpoint in every reduced polygon.

For width 4 we produced [the cuts](../runs/r17c_support/wide/proof.json)
but the search reached its 320-second wall limit. This gives **no**
exclusion for width 4. The wrapper omitted the interrupted child from
its CPU accounting, so the [compute summary](../runs/r17c_support/summary.json)
charges the entire wall limit rounded up. Width 3 generation and
enumeration used 23.22 CPU seconds inside the timed program and
26.735 seconds including startup. The verification logs are
[primary](../runs/r17c_support/main/replay.txt) and
[second checker](../runs/r17c_support/main/check.txt).
