# How many bodies must move to repair frame 9353?

The [input](../runs/r36b_replay/trial.json) was generated independently
on the alternate branch. Its enclosing radius is 2.9485268982654116,
but both local and online checks rejected pairs 0–4, 3–10 and 6–11.
Since the three pairs are disjoint, at least three bodies must move.
The calculations below strengthen this elementary observation for
bounded motions. They concern the mathematical 4096-vertex polygons
with true half-disk containment. They omit floating-point errors of
the judge. The cutoff is the exact decimal 2.9485269238856113.

## From poses to certified rows

A step means one millionth of displacement on an axis or one microradian.
For each of the 30 actual near contacts we propose a gradient using the
boundary of the polygon overlap at the input. Each retained row is checked
with the [round 17 inner polygons](../r17c/README.md) for motion up to
seven steps in every component. The angle of body 8 is absent from these
rows. The [round 34 triangle checks](../r34a/README.md) supply another
13 rows for the two nearly opposed diameters on bodies 0 and 3.
The wall order is unchanged from the other branch and uses both ends
of body 1. Positive triples of wall normals eliminate the unknown
enclosure center.

Let x be the absolute integer pose increments and y contain the same
angle increments with every center increment measured relative to body 1.
Eliminating the translation from an integer row increases its right side
by seven times the one-norm of its total translation coefficient.
The [checked dual procedure](../r26/README.md) supplies additional
necessary inequalities in y. Substituting y back in terms of x assigns
the two center coefficients of body 1 to the negative sums of the other
center coefficients. Keeping the full absolute translation variables
is important when counting bodies that remained fixed.

## Testing movement support

The [support brancher](cardinality.inc) extends the round 34 domain
solver at compile time. Each body has up to 15³ pose options, ordered
lexicographically. The middle option is the zero increment. After
propagation we count bodies whose remaining domains omit zero. If
this count exceeds the movement cap we reject the node. For any
undecided body branch first on its zero option alone and then on
the domain with zero removed. Once the cap is exhausted only the first
branch is possible. The original solver finishes the pose assignments
when the movement decisions are fixed. Dropping the angle of body 8
can only lower the apparent count. The cardinality bounds consequently
hold for all true repairs in the stated model.

There are at most four terms per row, each involving three coordinates
of magnitude at most eight and coefficients bounded by 10¹⁵, so the
signed 64-bit projection and slack calculations are safe. The
[control](../../solutions/round15_official.json) uses the archived
cuts of its own graph at a looser 2.948526931600 cutoff. Zero movement
is admitted.

## Reproduction

Start in the puzzle root with the locked environment and a C++17
compiler. The three generation commands require fresh output directories
and run serially. Use an isolated copy with the three archived r37c
directories moved aside. The final support search uses the remaining
CPU allowance. Timing can change the last completed support cap.

```sh
export PYTHONPATH=experiments/r37c:experiments/r34:experiments/r34a:experiments/r26:experiments/r25:experiments/r17c:experiments/r29:experiments/r31b:experiments
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
.venv/bin/python experiments/r37c/cuts.py
.venv/bin/python experiments/r37c/solve37.py
.venv/bin/python experiments/r37c/cardinality.py
.venv/bin/pytest -q tests/test_repair37.py
```

To verify the polygon certificates on the archived inputs, use
`.venv/bin/python -c 'from solve37 import projected; print(projected(replay=True)[0].shape)'`
with the same exports. The regression test checks the conversion from
relative to absolute rows and compares support caps against brute force.

## Results

The [domain search](../runs/r37c_domain/result.json) excluded all
simultaneous changes of up to three steps in each of the 45 components
of frame 9353 in 38,101 nodes. The four-step absolute search and the
five- and six-step relative searches reached their time limits.

The [support search](../runs/r37c_cardinality/result.json) excluded
at most 11 moving bodies within an absolute seven-step box. Its
11-body run needed 31,823 nodes and 29.96 CPU seconds. The 12-body
test timed out. Therefore reaching the cutoff inside this larger
box requires changing at least 12 of the 15 bodies. Feasibility
with 12 or more is open. Both controls admitted zero displacement.

The [certificates](../runs/r37c_cuts/certificate.json), domain
search and support-cap runs used 15.71, 120.24 and 84.17 CPU seconds
respectively, including the child solvers. Summed elapsed time was
226.94 seconds. No competitive grid survived to validation. The
calculation uses the stored alternate file alone as the target and
the accepted round 15 geometry only as a positive control.
