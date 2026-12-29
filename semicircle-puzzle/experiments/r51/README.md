# Joining two support arcs

Given a fixed wall f and a radius R, its feasible enclosing centers
lie on a circle of radius R for an endpoint or R − 1 for a radial
center. Each guessed free integer center adds a second circle.
The [nested sweep](../r46b/two46.cpp) chose one integer center,
solved for the enclosing center and swept the entire second free
wall for each choice. The [new sweep](join51.cpp) computes the
two lists independently and joins them.

## Coordinates and cuts

Use grid steps of 10⁻⁶ throughout the native code. Write O for the
reference center, F for the fixed point and ρ for the distance to
the fixed wall at the top of the band. Put n = (O − F)/‖O − F‖,
let u be its perpendicular, and set b = F + ρn. Every nearby
enclosing center can be written

    c = b + s u + e n
    e = √((ρ − δ)² − s²) − ρ

where δ is the decrease from the high radius in grid steps.
The center bound 0.8 implies |s| ≤ 0.8. The normal correction
satisfies

    |e| ≤ δ + s² / (ρ − δ + √((ρ − δ)² − s²)).

The second term is below 1.7 × 10⁻⁷ steps for these radii. Relax
the other fixed-wall inequalities by the bandwidth plus 2 × 10⁻⁶
steps before intersecting the tangent half-lines in s.

For each free wall, orient the coordinate axes to solve for the
larger normal component. Enumerate integer points in the resulting
thin strip, bounded by 256 steps from the rotated reference along
each axis. For a point, intersect its circle with the fixed support
at both band endpoints. Project those two enclosing centers onto
u. The smaller and larger projections, padded by 2 × 10⁻⁶ steps,
form the interval used for matching.

Sort each list by lower endpoint. If every interval in the second
list has width at most L, the first list's interval [a,b] can meet
only rows whose lower endpoints lie in [a − L,b]. Advance the lower
cursor monotonically. Test overlap and solve again for the actual
radius and center using the R46 acceptance inequalities. This last
test checks the circle constraints of the fixed points, positive
balance and the center bound. The strips, interpolation and slack
windows are numerical devices. The comparison to the nested search
tests finite examples and supplies no global coverage guarantee.

## Ranking and completion

The join yields two integer wall positions. Evaluate all six tilts
with the [R49 conditional covariance](../r49c/README.md). Sort by
estimated log density, preserving encounter order on ties. The top
65,000 rows of each branch and parity go to the 27-variable solver.
The per-core hit counts cover only the processed prefix. Alternate
indices partition the R40 banks, so the prefix can be recovered as
`parity + 2 * arange(len(counts))`. The branch and parity are
recorded in the manifest, together with the deterministic seed
number and wall limit.

## Reproduction

Use the [locked environment and FLINT](../r14b/README.md) and a
C++17 compiler. The A and C scripts accept fresh destination paths.
The D scripts read the archived C schedules. For a full replay start
in a checkout with the round 51 output directories absent. The
time-limited prefixes depend on hardware and load.

```sh
export PYTHONPATH=experiments/r45:experiments/r44:experiments/r43:experiments/r42:experiments/r41:experiments/r40:experiments/r39:experiments/r38:experiments/r37:experiments/r36:experiments/r35:.cache/r14-geometry:experiments:experiments/r14b:experiments/r15:experiments/r17b:experiments/r28:experiments/r19:experiments/r21:experiments/r23:experiments/r24:experiments/r25:experiments/r26:experiments/r27:experiments/r29:experiments/r30
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export PYTHONPATH=experiments/r45b:$PYTHONPATH
export PYTHONPATH=experiments/r46:$PYTHONPATH
export PYTHONPATH=experiments/r47:$PYTHONPATH
export PYTHONPATH=experiments/r48:$PYTHONPATH
export PYTHONPATH=experiments/r49:experiments/r48b:experiments/r46b:$PYTHONPATH
export PYTHONPATH=experiments/r50:experiments/r49c:$PYTHONPATH
export PYTHONPATH=experiments/r51:$PYTHONPATH
for seed in 5101 5102
do
    .venv/bin/python experiments/r51/extend51.py "$seed" &
done
.venv/bin/python experiments/r51/arcs51.py
wait
for seed in 5121 5122 5123 5124
do
    .venv/bin/python experiments/r51/scan51.py "$seed" &
done
wait
.venv/bin/python experiments/r51/verify51.py --scans-only
.venv/bin/python experiments/r51/replay51.py
for seed in 5131 5132 5133 5134
do
    .venv/bin/python experiments/r51/complete51.py "$seed" --wall 205 &
done
wait
for seed in 5131 5132 5133 5134
do
    .venv/bin/python experiments/r51/resume51.py "$seed" &
done
wait
.venv/bin/python experiments/r51/verify51.py
.venv/bin/pytest -q tests/test_arcs51.py
.venv/bin/ruff check experiments/r51 tests/test_arcs51.py
```

The verifier rechecks hashes, integrality, parity, hit counts and
all seven specified wall distances directly from the printed core
and the two integer centers. It also reconstructs the exact visit
order up to each time limit. See the [round report](../round51_report.md).
