# Exchanging subsets between geometries

The independent [strict witnesses](../runs/r36a_strict/) supply the
30-pair layouts. For each of two 31-pair signatures use the smallest
positive-clearance fit in the [round 44 comparison](../runs/r44d_distance/result.json).
No public coordinates enter the exchange.

## Reproduction

Run in a fresh checkout with the round 45 arm A output directories
absent. A timed prefix depends on machine load. The archived arrays
allow downstream diagnostics to run separately.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export PYTHONPATH=experiments/r35:experiments
.venv/bin/python experiments/r45a/align45.py
.venv/bin/python experiments/r45a/exchange45.py 4501 &
.venv/bin/python experiments/r45a/exchange45.py 4502 &
wait
.venv/bin/python experiments/r45a/polish45.py
.venv/bin/python experiments/r45a/grid45.py
.venv/bin/pytest -q tests/test_exchange45.py
.venv/bin/ruff check experiments/r45a tests/test_exchange45.py
```

For a pilot replay in this checkout pass `--suffix _replay` and
`--limit N`, using the archived count of pairs as N. The 300-second
wall limit still applies. Each row of `states.npy` stores both outputs
from the penalty optimizer, free first, then fixed. The corresponding
two rows of `history.tsv` share a trial, alignment index and donor mask.
Each set bit chooses its donor pose. The code tests nonempty subsets
of the changed labels on the closest assignments and on those with 28
shared pairs. It interleaves low-penetration exchanges on other assignments
and perturbations about individual centroids.

## How the comparison works

Match poses by minimizing squared centroid displacement plus a weighted
squared difference of unit normals. Alternate assignment with planar
rotation, including a reflected start. Of 227 fitted correspondences,
the closest for each parent pair preserve 27 or 28 pair contacts and
all ten wall incidences at distance tolerance 0.0001.

Both arms first project for twelve damped Gauss–Newton steps with
radius held at 2.948680774624. The fixed arm puts both positive and
negative shared gaps in the least-squares objective. The free arm
penalizes only violations. Both then release every pose and the radius.
The preliminary constraints can have nonzero residuals. Penalty radii
are screening values and are never reported as competition scores.

Select diverse starts by sorted distances between disk centers and
between semicircle centroids. Fit both members of each selected pair.
Close to opposed diameters with staggered centers, replace the
nonsmooth gap locally by two endpoint-to-line constraints. Check all
105 analytic pair clearances again after fitting. Distinct survivors
must have positive numerical clearance, a wall-labeled graph signature
different from all four parents at tolerance 0.0001, and a maximum
change above 0.005 in the sorted distances relative to every parent.
This comparison does not certify a globally new graph.

## Outcomes

The two pilots completed 5,557 matched starts. The fixed projection
reduced shared-contact RMS error on 4,137 and reduced the later penalty
radius on 2,533. The [geometric fit](../runs/r45a_polish/result.json)
covered both members of 241 selected pairs before its CPU cutoff.
All 482 fit outputs had positive numerical clearance. The distinct
survivors included 120 free and 87 fixed fits, with 55 signatures
across the two arms. These counts refer to a selected set.

| Method | Seed and trial | Best distinct numerical radius | Unrounded polygon fit | Pinned six-decimal score |
| --- | --- | ---: | ---: | ---: |
| Free | 4501, 347 | 2.9555127040095805 | 2.955318230182855 | [2.9553196033410734](../runs/r45a_grid/free.validation.json) |
| Fixed | 4502, 1486 | 2.950524598036163 | 2.95037383932313 | [2.9503751364526503](../runs/r45a_grid/fixed.validation.json) |

The [fixed result](../runs/r45a_grid/fixed.json) came from assignment
194, a reflected alignment with 26 shared pairs and 10 shared walls.
Take labels 5, 7, 10, 11 and 12 from the aligned 31-pair donor
`b47f4358812c807b3200` and the remaining ten from strict B.
Equivalently, insert those ten changed labels from B into the donor.
The same exchange with free initial relaxation reached 2.979527246341212.
The 28-pair fixed fit improved on the 31-pair family, while trailing
the 30-pair parents. Interpolate toward a direct polygon optimization
and rotate and round 8,192 signed phases per tested interpolation
fraction. Both selected files used 99.5% of the polygon displacement.
Both pass the pinned scorer and have genuine overlap. For example, the
[fixed audit](../runs/r45a_grid/fixed.audit.json) estimates at least
1.000931129 × 10⁻⁶ true intersection area on one pair, while the largest
official polygon area was 9.992197218 × 10⁻⁷.

## Following the remaining motion

The 28-pair strict numerical fit has four opposed pairs, (4,7), (5,11),
(6,8) and (9,10). Both endpoints of bodies 3 and 12 reach the wall.
The active Jacobian including the radius has rank 44 at tolerance 10⁻⁷,
leaving a single linear motion after removal of rotation. The
[continuation](../runs/r45a_flex/result.json) takes tangent steps up
to 0.025 in the pose and radius coordinates and corrects the equalities
by Newton iteration. The first new contacts were (6,9) at
2.950872608962975 and (7,11) at 2.9601616555597703. From each endpoint
we tried leaving one of the previous 44 support equations. The
[follow-up](../runs/r45a_events/result.json) finished the four missing
paths. Of 88 releases, 81 reached another contact, six stopped at a
path limit and one correction failed. Of 180 departures at four nearby
events, 18 were started in order of initial radial slope, including
four returns. Sixteen reached another contact, one reached a path
limit and one hit the CPU cutoff. No sample improved on the starting
fit. The remaining branches are untested.

These diagnostics use the archived 28-pair state and the saved index
ordering. Replay them after the grid comparison. For an exact replay
of the last diagnostic keep the archived continuation and its recorded
timed prefix. The final import-order edit has an archival patch.

```sh
.venv/bin/python experiments/r45a/flex45.py
.venv/bin/python experiments/r45a/events45.py
patch --quiet -o - experiments/r45a/events45.py experiments/r45a/events45.patch | sha256sum
.venv/bin/semipack validate experiments/runs/r45a_grid/free.json
.venv/bin/semipack validate experiments/runs/r45a_grid/fixed.json
```

The pilots used 294.214 and 294.203 wall seconds. The five diagnostics
shared the remaining allocation and used 190.739479 CPU seconds.
Total measured CPU time was 691.8691465 seconds.
