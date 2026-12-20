# Soft-mode correction of contact slacks

The reference is the [round 9 B unrounded state](../runs/r9b_angles/joint.json).
The [round 15 file](../../solutions/round15_official.json) sets only the
cutoff and fallback. Neither the user's accepted poses nor public
coordinates determine the derivatives. Angles are in radians and grid
lengths in millionths of a radius unit.

## D. Measuring the nonlinear loss

Start by restoring the analytic mode coordinates (450,110,0,0) in
microsteps on the equality branch with pair area target 0.999997 × 10⁻⁶.
Fit three coefficients per row to the linear slack remaining after full
Newton restoration at the eight noncentral points of a three by three
grid with half-widths (350,250). The columns are a², 2ab and b².
The tested points are distinct from those used in the fit. See
[the full record](../runs/r17d_modes/result.json).

Across 30 held-out restored states, the median of the largest absolute
pair-row error fell from 0.07629 to 0.00177 microsteps. The maximum
fell from 0.22047 to 0.00568. In each case at least one linear contact
would have failed at zero slack. These are continuous equality-branch
tests. They do not establish these error bounds at arbitrary grid poses.

A [stationarity check](../runs/r17d_modes/stationary.json) uses the
analytic second variations of round 13. We project the radius derivative
onto the current four-dimensional tangent space, take a Newton step,
restore all equalities, then recompute the tangent basis and stresses.
The radius moves from 2.948526549764403 to 2.9485265497592494. The
final force residual is 1.68 × 10⁻⁹ with positive weights. The smallest
reduced eigenvalue is approximately 0.0560. This is numerical evidence
of stationarity in an unrounded active-set model. It gives no rigorous
lower bound on any feasible packing.

## B. Integer search

Use the [round 15 pool](../runs/r15a_bank/pool.npy) in consecutive
blocks of 45,000. Sort each block by angle and use three interleaved
slices. Both parameter sets see the same ordering. When two frames
are within 540 microradians of the basis anchor, reuse its integer
change of coordinates but refactor the real matrix for the new frame.
Search the [projected error ball](../r14b/README.md) around the shifted
reference. The shift in the penalty is now zero. The target radius is
the current best plus 0.0002 microsteps.

| Seeds | Soft spread | Twist scale | Mean | Nominal amplitude | Error radius |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1701 to 1703 | 260 | 0.47 | 0.0080 | 730 | 0.072 |
| 1704 to 1706 | 435 | 0.63 | 0.0078 | 980 | 0.069 |

For each pair, estimate how negative its linear slack might be using
the smallest eigenvalue of the fitted quadratic over a nominal
ellipse of axis ratio 0.75. Cap the relaxation at 0.15 and add small
heuristic allowances as listed in project.py. This is a screening
heuristic. The branch kernel uses 24 pair constraints and eight
balancing wall triples. For each row and suffix assignment, it prunes
when the deficit exceeds the row norm on the free coordinates times
the remaining error radius. It caps enumeration at 40,000 nodes or
512 leaves per frame. At returned leaves all 41 rows are evaluated
with the corrections, including all 55 balancing wall triples. The
remaining trials must pass the nonlinear tests and serialized judge.
The search cannot exclude other frames, core choices, or corrections.

Calibration used the first 150 profiles plus five archived frames
to choose an error radius and a separate group of 450 nearby angles
to check reuse. These preliminary measurements are excluded from the
timed pilots. The regression suite independently enumerates a small
triangular example and recovers the exact accepted file at profile
index 37611.

## Reproduction

Start at the puzzle root with a C++17 compiler supporting OpenMP SIMD
and the optional dependency described in [round 14](../r14b/README.md).

```bash
export PYTHONPATH=.cache/r14-geometry:experiments:experiments/r14b:experiments/r15
.venv/bin/python experiments/r17b/pilot.py 1701 --run-id repeat_1701
.venv/bin/python experiments/r17b/pilot.py 1701 --replay
.venv/bin/pytest -q tests/test_r17b.py
```

To regenerate the two diagnostic JSON files in a disposable checkout
run `.venv/bin/python experiments/r17b/curvature.py` and
`.venv/bin/python experiments/r17b/stationary.py`. The former writes
the fitted coefficients used by the pilots. Use the archived file to
replay the searches and preserve the manifest checksum.
