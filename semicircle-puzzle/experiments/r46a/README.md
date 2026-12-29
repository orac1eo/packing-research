# Changing opposing diameter pairs together

The target is the [round 45 fit](../runs/r45a_polish/survivors.json)
from seed 4502, trial 1486. Its four pairs with opposite normals are
(4,7), (5,11), (6,8) and (9,10). The previous
[single-contact continuation](../r45a/README.md) tested 88 departures
after tracing the remaining motion. Here the comparison changes
the initial orientations and positions of whole pairs. Both methods
eventually release every pose.

## Reproduction

Run from the puzzle directory with the archived input files and a
fresh output directory for each run. Timed prefixes depend on load.
For an individual pilot replay, append `--suffix _replay --limit N`,
where N is its archived count of matched starts. The wall limit still
applies.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export PYTHONPATH=experiments/r35:experiments
.venv/bin/python experiments/r46a/align46.py
.venv/bin/python experiments/r46a/exchange46.py 4601 &
.venv/bin/python experiments/r46a/exchange46.py 4602 &
wait
.venv/bin/python experiments/r46a/refit46.py
.venv/bin/python experiments/r46a/switch46.py
.venv/bin/semipack validate experiments/runs/r46a_check/single.json
.venv/bin/semipack validate experiments/runs/r46a_check/collective.json
.venv/bin/pytest -q tests/test_exchange46.py
.venv/bin/ruff check experiments/r46a tests/test_exchange46.py
```

## Design

Align each independent [round 36 strict layout](../runs/r36a_strict/)
and the two [31-pair fits](../runs/r44d_distance/result.json) to
the target using centroids and normals. The [309 alignments](../runs/r46a_align/result.json)
preserve up to 27 of 28 pair edges. Requiring two of the four opposed
pairs to lose their edge reduces the maximum to 22. An edge can
survive a change from flat contact to arc contact.

Use 30-pair donors for seed 4601 and 31-pair donors for seed 4602.
Retain assignments sharing at least 20 pair edges. An opposed pair is
eligible if its two donor normals differ from opposition by more than
0.08 radians. Compare assigning one eligible pair to the donor with
assigning that same pair and one to three others. Keep the assignment
of the other seven labels identical in both treatments. Rank their
128 masks by the sum of squared crossing penetrations over both
treatments and sample ranks 1, 2, 5, 13 and 36. On selected pairs
interpolate between the old and new area centroids with weights
0, 0.5 or 1 and use the new angles. Some starts therefore recur.

During twelve projection steps keep the radius fixed and penalize
loss of shared contacts, overlap and displacement from all four
relative angles. The angles are soft targets. Release them and
the radius for the same L-BFGS schedule. Log both members of each
pair in `history.tsv` and save the resulting states in `states.npy`
in single, collective order. All distances use unit semicircle radii.
Penalty estimates are screening values.

For each chosen start, fit both outputs by free geometric SLSQP.
Test all 105 clearances independently. Qualifying geometries have
positive numerical clearance, a different wall-labeled graph
signature at tolerance 0.0001 from every parent, and a change above
0.005 in the sorted distances between disk centers or centroids
relative to each parent. Track whether each signature occurred
among the 55 surviving signatures in round 45. The target continuous
radius is 2.949180774624. Use direct polygon constraints and a signed
grid phase search on the best qualifying geometry per treatment.

## Results

| Seed | Matched starts | Distinct single descriptors | Distinct collective descriptors | Collective opened more pairs | Collective lower penalty radius |
| --- | ---: | ---: | ---: | ---: | ---: |
| [4601](../runs/r46a_s4601/result.json) | 1,520 | 1,380 | 1,478 | 1,093 | 669 |
| [4602](../runs/r46a_s4602/result.json) | 1,551 | 1,456 | 1,507 | 1,130 | 783 |

A descriptor consists of an alignment index, a donor mask and the
centroid fraction. Before projection exactly one pair had departed
from opposition in each single treatment. In the collective arm
1,559 starts changed two, 1,218 changed three and 294 changed all
four. After projection the median counts were two and three.
Following free relaxation, 29 collective and no single outputs came
within sorted-distance tolerance 0.02 of a 30-pair parent.

## Radial comparison

A reflection through a line across the center preserves both the
distance of each disk center from the origin and its dot product
with the unit normal. Compare these two invariants for the 16
survivors closest in radius to the 28-pair input. Test a rotation
and a reflected rotation jointly. At each trial angle pair, assign
labels using the cheaper action on each edge, then refit the two
angles to the assignment. A maximum discrepancy below 0.0001
in disk centers and unit normals counts as a numerical match. The
two round 36 constructions provide the independent positive control.

## Fitted geometries

The [matched fit](../runs/r46a_check/fits.jsonl) completed 121 pairs
by the wall guard. Of the 242 outputs, 241 passed the numerical
clearance check. Six optimizations lacked a success flag, including
the one excluded for penetration. Among positives, 116 single and 86
collective layouts met the distance and signature criteria. Together
they gave 132 signatures, of which 129 were absent from the 55
qualifying signatures in round 45. No distinct fit reached the target.

The collective arm recovered the 30-pair parents 20 times, with
best numerical radius 2.948680959643885. Its best different fit was
seed 4602 trial 932 at 2.954406977209017. That signature had
already appeared in round 45. Excluding those earlier signatures
gave 2.957732357855246 from seed 4601 trial 1009.

The best single fit was seed 4602 trial 732, alignment 257, mask
14368 and centroid fraction zero. It gave numerical radius
2.950524598036359 and signature `2bbd2a5250206c1e799d`, with
28 pair and 10 wall contacts. Its unrounded polygon fit reached
2.9503738393276056. The [pinned print](../runs/r46a_check/single.validation.json)
scored 2.950375271851005. The [audit](../runs/r46a_check/single.audit.json)
detected real overlap.

The best qualifying collective geometry reached unrounded polygon
radius 2.9542137652746443. Its [grid print](../runs/r46a_check/collective.validation.json)
passed at 2.954215568571571 with [true overlap](../runs/r46a_check/collective.audit.json).
Both prints retain the graph signatures of their geometric fits.

The [switch test](../runs/r46a_switch/result.json) found one
numerical match among the 16 comparisons. Reflect round 45 source
labels 5, 11 and 12 in a radial line at angle −0.01881423180346367,
rotate all 15 poses by 0.01775045273722379 radians, and exchange
labels 11 and 12. The resulting coordinates and unit normals match
the second 28-pair fit to within 1.67 × 10⁻⁷ in Euclidean distance.
The round 36 positive control had maximum discrepancy 1.28 × 10⁻⁷.
The fitted relation is numerical. It does not establish exact
equality of the radii or prove optimality.

The two pilots used 473.040 and 473.042 wall seconds. The alignment,
refitting, printing and reflection checks used 239.4061479 CPU seconds.
Total measured CPU time was 952.3700161 seconds.
