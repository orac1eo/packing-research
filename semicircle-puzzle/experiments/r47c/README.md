# Moving connected groups between two mirror families

Use both [round 36 strict witnesses](../runs/r36a_strict/) and the
two independently fitted 28-pair layouts from
[round 45](../runs/r45a_polish/survivors.json) and
[round 46](../runs/r46a_check/survivors.json). Their graph signatures
are `d0d578136aa66712c080` and `2bbd2a5250206c1e799d`. No public
poses enter this search.

## Reproduction

Run from the puzzle directory with the previous round inputs and
fresh output directories. The archived trial histories and arrays
are the inputs to the final diagnostic. For a single pilot replay
in the same checkout, append `--suffix _replay --limit N` using the
archived number of pairs for N. Time limits still apply and machine
load can change the prefixes.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export PYTHONPATH=experiments/r35:experiments
.venv/bin/python experiments/r47c/groups47.py 4721 &
.venv/bin/python experiments/r47c/groups47.py 4722 &
wait
.venv/bin/python experiments/r47c/check47.py
.venv/bin/python experiments/r47c/switch47.py
.venv/bin/semipack validate experiments/runs/r47c_check/free.json
.venv/bin/semipack validate experiments/runs/r47c_check/rigid.json
.venv/bin/pytest -q tests/test_groups47.py
.venv/bin/ruff check experiments/r47c tests/test_groups47.py
```

## Method

Seed 4721 transfers a group from either 28-pair layout to either
30-pair layout. Seed 4722 reverses these roles. Match centroids and
orientations by the [round 45 assignment](../r45a/README.md), keeping
at least 22 common pair contacts. At distance tolerance 0.0001,
enumerate all connected subsets of the donor graph with sizes two
through eight. Per size and alignment, sample up to 96 subsets. Keep
those with total centroid displacement above 0.45 and take ranks
1, 2, 3, 6 and 11 where available by sum of squared crossing
penetrations. Each direction gave 4,865 proposals across 139
alignments. The shuffled first pass gives 40% of groups an additional
rotation about their mean area centroid. The logged loss precedes
this rotation. Distances use unit semicircle radii and angles use
radians.

Both treatments start from identical poses. Apply fifteen damped
Gauss–Newton steps to reduce pair and containment violations at
radius 2.948680774624. The free arm gives each body three independent
coordinates. In the rigid arm two translation components and one
rotation parameter move the selected group. The Jacobian uses the
velocity of each disk center under rotation about the group mean.
After solving the linearized system, apply a finite rotation and
translation to preserve internal geometry. Other bodies remain free.
Then release all 45 coordinates and the radius in both arms for the
same L-BFGS penalty schedule. Each `states.npy` row records the free
and rigid outputs in that order. The penalty radius serves only to
select starting points for geometric fitting.

Fit both members of selected pairs using free SLSQP. A different
survivor requires positive numerical clearance, a different
wall-labeled graph signature from all four inputs at tolerance 0.0001
and sorted center or centroid distances changing by more than 0.005
relative to every input. Count internal donor contacts retained after
fitting on pairs where both members have positive clearance. The
target radius is 2.949180774624. Check the best different survivor
of each treatment after direct polygon optimization, signed grid
rounding, pinned CLI evaluation and the independent shape audit.

## Pilot outcomes

| Seed | Host pairs | Starts | Rotated groups | Lower penalty radius with rigid groups | CPU s | Wall s |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| [4721](../runs/r47c_s4721/result.json) | 30 | 997 | 426 | 286 | 276.205 | 414.295 |
| [4722](../runs/r47c_s4722/result.json) | 28 | 1,005 | 427 | 289 | 273.802 | 414.958 |

Rigid projection had higher median residual loss for both seeds.
For seed 4721 the median squared residual was 0.430 versus 0.227
for free motion. For 4722 the corresponding values were 0.446 and
0.235. The rigid arm gave the smaller penalty radius in 575 of
2,002 comparisons. Every tested alignment, group and angle combination
was unique within its pilot. The counts refer to proposals and do
not measure the number of distinct final geometries.

## Full release and contact retention

The [comparison](../runs/r47c_check/comparison.json) completed 126
matched pairs. Of 252 fits, 245 reported optimizer success and 249
had positive numerical clearance. Both members passed the clearance
test on 123 pairs. Rigid initialization retained 371 of their 393
internal donor edges. Free initialization retained 365. The rigid arm
kept more edges in seven pairs, while the free arm kept more in four.
In 88 pairs the two fits ended with the same graph signature. The
rigid treatment lowered the numerical radius by more than 10⁻⁶ in
13 cases, the free treatment in 23. The samples were selected by
penalty radius and distance. They do not estimate overall success rates.

We found 62 different qualifying signatures. Forty of those were absent
from the round 44 two-axis fits and the round 45 and 46 survivors.
Neither arm found a different geometry within 0.0005 of the best
numerical radius. Both returned to 2.948680959644 on a known parent,
including both versions of the five-body exchange in trial 410 of
seed 4721.

## Another partial reflection

The [reflection comparison](../runs/r47c_switch/result.json) groups
positive-clearance fits by signature. Among 28-pair graphs, it checks
the lowest pair of representatives within 10⁻⁶ in radius for which
at least one signature was absent from the previous survivors.
Exactly one such pair occurred. Both fits came from seed 4722.

* The rigid fit from trial 967 has signature `05090da56a95a31c94db`,
  already seen in round 46. Its radius was 2.953084519428784.
* The free fit from trial 946 has signature `ea5dfab3c88a124a8a8c`.
  Its radius was 2.953084519428787.

Reflect source labels 5, 11 and 12 of trial 967 across the radial
line at −0.03556027358459965 radians, turn the whole layout by
−0.03807087822378427 radians, then exchange labels 3 and 8 and
labels 11 and 12. The maximum center or unit-normal discrepancy to
trial 946 is 6.32 × 10⁻⁸. The [round 46 control](../r46a/README.md)
gave 1.67 × 10⁻⁷ on the two input 28-pair layouts using the same
three source labels. This is a numerical relation. Equality of the
two radii has no exact certificate here.

In the [round 45 fixed fit](../runs/r45a_grid/result.json) and the
[rigid trial 967 fit](../runs/r47c_check/result.json), all three edges
within the reflected set are active. Its incident external pairs
are (0,5), (4,5), (5,7), (5,10) and (10,12) in both fits. The two
28-edge sets differ only around body 6. Trial 967 replaces (6,8)
and (6,13) by (3,6) and (6,9), with double wall contact moving
from 3 to 8. Pair (6,9) appeared as a first event in the earlier
[continuation](../runs/r45a_flex/result.json). A natural follow-up
is to reassign the opposed partner of body 6 while constraining the
three-body group and its five external incidences.

| Arm | Continuous polygon radius | Pinned print | Shape audit |
| --- | ---: | ---: | --- |
| Free | 2.9529365635419467 | [2.9529378408675164](../runs/r47c_check/free.validation.json) | [Overlapping](../runs/r47c_check/free.audit.json) |
| Rigid | 2.9529365635380516 | [2.952937969179398](../runs/r47c_check/rigid.validation.json) | [Overlapping](../runs/r47c_check/rigid.audit.json) |

Both signed prints pass the pinned scorer. The geometric audit uses
the original half disks. The diagnostics used 224.1292291 CPU seconds
including the CLI checks. Total measured CPU time was 774.1363976
seconds.
