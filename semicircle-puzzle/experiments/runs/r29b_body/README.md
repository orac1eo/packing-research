# Conditional exclusion for body 13

Take any of the four saved below-target rejections from round 28.
Hold the poses of bodies **3, 7, 12, 14** at their printed values,
using zero-based labels. In the exact 4096-vertex polygon model,
no integer change of up to **1,024** steps in each component of
body 13's pose brings all four intersection areas down to 10⁻⁶.
One step is one millionth of a length unit or one microradian.
This is a local necessary condition independent of the container,
the other ten bodies and all other pair tests. A common integer
translation of the group leaves the statement unchanged when
the displacement of 13 is measured relative to that translation.

Consequently, moving 10 or changing a wall support elsewhere cannot
by itself help within the tested box. At least one of the four named
neighbors must change relative to the frame, or 13 must move farther.
The conclusion does not identify a sufficient repair. It does not
bound floating-point roundoff in the judge.

| File | Upper bound on the largest absolute displacement after the first cuts | Poses remaining after the second cuts |
| --- | ---: | ---: |
| [Incumbent](solutions.json) | 30 | 1 with all five contacts |
| [2801](r28b_s2801.json) | 30 | 0 with just the four named contacts |
| [2802](r28b_s2802.json) | 30 | 0 with just the four named contacts |
| [2803](r28b_s2803.json) | 29 | 0 with just the four named contacts |
| [2811](r28c_s2811.json) | 29 | 0 with just the four named contacts |

The positive control admits the unchanged pose under all five necessary
rows, including contact 10. Only the pinned scorer establishes its
competition score. Within width 64 a second set of four neighbors
(3, 7, 10, 12) suffices to rule out 2801, 2802 and 2811. Minimality
in the stored tables concerns subsets of the proposed inequalities.
A positive count does not prove actual geometric feasibility.

## Constructing necessary inequalities

For a fixed neighbor propose an integer row

    a x + b y + c h ≤ d

where x, y, h are integer changes to the pose of 13. Polygon derivatives
suggest the coefficients and numerical intersections select small
inscribed polygons. Neither numerical approximation is used to decide
whether an exclusion holds. The verification checks actual coordinates
of inner vertices by the [round 17 construction](../../r17c/README.md).
Here S = 10²⁶ is the vertex scale, F = 10⁹ the row scale and U = 10⁶
the number of steps per unit.

At every integer h between −K and K, rotate the inner polygon of 13
by h/U. The truncated degree-seven Taylor series has coordinate error
at most (0.001024)⁸ / 8! before rounding. Multiplication by S puts
that remainder below 0.004. Rounding each trigonometric value toward
zero and flooring the two matrix products changes the rotated vertex
by less than 10/S in Euclidean norm overall. This is well within
the inward margin above 4 × 10⁻¹⁷ in the round 17 construction.
Taking any cyclic subset of those vertices still gives an inner
polygon. The stationary polygon needs no rotation.

Let n = a x + b y and v = −b x + a y. Both absolute values are at
most 1.01 √2 F K, since the program bounds the coefficient norm.
All translations violating the proposed row therefore satisfy

    d − c h ≤ n ≤ 1.5 F K,    |v| ≤ 1.5 F K.

Enlarge each interval by one projection unit before converting its
four corners to the S lattice. The resulting projection disturbance
is below √2 × 1.01 F U / S < 1, so the convex hull still contains
the entire original rectangle. At every such corner integer clipping
gives a lower bound on twice the overlap area in S² units exceeding
2 S² / U. For fixed h, convexity and Brunn–Minkowski extend this
strict inequality to every translation in the hull. The proof
enumerates h, and makes no interpolation claim for fractional h.

## From 1,024 steps to 64

Write A z ≤ b for the four [wide cuts](wide/result.json). For each
signed coordinate vector e, choose a nonnegative integer multiplier
vector m, take L = 10¹⁸ and compute

    eᵀ z ≤ floor((mᵀ b + 1024 ‖mᵀ A − L eᵀ‖₁) / L).

This is the sum of the weighted inequalities plus an allowance for
the residual on the initial box. Floating-point optimization only
suggests m. Integer arithmetic gives an upper bound at most 30 in
each signed direction, so it suffices to check the stored width-64
cuts. At width 64, enumerate all (x,h) and intersect integer y
intervals using signed floor and ceiling division. The subset tables
list the exact counts for this relaxation.

The [design diagnostic](design.txt) studied a continuous linear
approximation. After certification the five narrow cuts still have
a positive normalized deficit for 2801, 2802 and 2811. Their stored
nonnegative multipliers m give the lower bound

    (−mᵀ b − 64 ‖mᵀ A‖₁) / (F ‖m‖₁)

on any uniform row allowance in millionths. The value for 2803
does not exclude real coordinates. Its integer count is zero.

## Reproduction

Run these commands from the project root with the locked environment.
Each generation command requires its own unused output location.
The second command creates a subdirectory named wide. The tests
verify the archived integer bounds and interval counts.

```sh
export PYTHONPATH=experiments:experiments/r25:experiments/r17c
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
.venv/bin/python experiments/r29/body13.py --out experiments/runs/repeat29body
.venv/bin/python experiments/r29/body13.py --out experiments/runs/repeat29body --wide
.venv/bin/pytest -q tests/test_body29.py
```

The width-64 run used 4.260 CPU seconds and 4.233 wall seconds with
startup. The width-1024 run used 22.090 CPU seconds and 22.157 wall
seconds. The preliminary LP used 0.517 CPU and 0.497 wall seconds
inside the program. An extra two seconds on both measures cover
setup for the diagnostic and input inspection. The source hash in
inputs.json predates the addition of the wide mode. The wide manifest
records the final script hash.
The final script reproduced all five narrow case files byte for
byte in an independent verification run (8.357 CPU seconds, 8.612
wall seconds, counted separately from experiment time).
