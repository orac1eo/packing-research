# Which subsets can be reflected?

Consider a single reflection about any line through the enclosure center,
applied to a subset of the 15 poses. Reflecting the complementary subset
produces a congruent result. All labels start at zero.

* **Strict witnesses.** For [round 12](../../solutions/round12_continuous.json)
  and both [round 36 witnesses](../runs/r36a_strict/result.json), the only
  possible proper, nonempty subsets up to complementation are {3} and
  {3, 6, 8}. At the near-neighbor cutoff of 0.0001, every feasible result
  has one of the two known graphs. A radial reflection of the singleton
  preserves the graph. The triple switches the graph. This statement
  concerns the three fixed starting configurations.
* **Polygon tolerance.** On the two round 35 configurations and the
  round 40 and 41 grids, the same subset obstruction survives perturbations
  as large as **0.025 per body**. The budget is the Euclidean norm of
  the center displacement plus the absolute change of angle in radians.
  It is measured from each pose after the prescribed reflection or identity,
  in coordinates relative to the stored enclosure center. A common change
  of coordinates is harmless. The result concerns subset choices only.
  It does not classify graphs after arbitrary perturbations.

| Centered source | Remaining smaller sides of a cut |
| --- | --- |
| [35 A](../runs/r35a_compare/a.json) | {1}, {1, 6, 8} |
| [35 B](../runs/r35a_compare/b.json) | {1}, {1, 8, 9} |
| [40](../runs/r43b_centers/40.json) | {1}, {1, 8, 9} |
| [41 rejection](../runs/r43b_centers/41.json) | {1}, {1, 8, 9} |

The last two use decimal numerical enclosure centers. These fixed-center
results apply to the ideal 4096-vertex polygon model with pairwise area
at most 10⁻⁶. They give necessary conditions, even for an invalid input
like the round 41 rejection. No bound on floating-point judge error or
sequence of multiple reflections follows. No improved grid was found.

## Proof

For a reflection H, the area of H(i) intersected with j equals that of i
intersected with H(j), since H is an isometric involution. The same holds
for interior intersection. Draw an undirected conflict edge when a pair
cannot have opposite reflection decisions. Every admissible subset must
be a union of components. For an initially feasible configuration and
exact pair tests this condition suffices for the unperturbed reflection,
since within-group geometry and containment are unchanged. For exclusion,
a spanning forest of proved conflicts suffices. Each edge in our
certificates carries a witness valid on an entire closed interval.

Two charts cover all axes. With sign s in {−1, 1} and −1 ≤ t ≤ 1, use

    H(t) = s / (1 + t²)  [ 1 − t²      2t    ]
                         [   2t      t² − 1  ].

For a proposed point q in the stationary body j, also check H(t)q in i.
For center p and normal n, a disk of radius r about x is internal if

    (1 − r)² − ‖p‖² − ‖x‖² + 2 p·x > 0
    n·(x − p) > r.

Use x = q or H(t)q. In both cases ‖x‖ = ‖q‖. Multiplying by 1 + t²
gives quadratic tests. The [integer checker](proof43.py) checks endpoints
and any minimizing interior vertex. Coordinates use scale 10³⁰.
[Round 12 Taylor bounds](../r12_certificate.py) followed by flooring give
less than two scale units of error per normal component. The disk test
bounds ‖x − p‖ by one, so eight units of slack suffice. A zero radius
certifies a common interior point and hence strict overlap. The checker
sorts each chart's dyadic intervals and verifies both endpoints and
every consecutive boundary exactly. Floating-point samples only suggest
points and edges.

For polygon conflicts use r = 0.000566 plus the perturbation allowance.
Moving one pose by the allowed amount changes every support value in
a unit direction by at most that amount. This follows from the triangle
inequality and the unit bound on distance from a body center. Thus a
disk of radius 0.000566 about the same point survives in each half-disk.
The arc chord loss is at most π²/(8 × 4095²) < 10⁻⁷. Both ideal polygons
therefore contain the same disk of radius 0.000565, whose area exceeds
10⁻⁶. This proof works for either choice of which endpoint to reflect.

## Graph stability and controls

The [strict replay](verify43.py) also checks both round 36 reference
graphs. Inner point pairs bound each edge distance below 0.00002 and
separating axes bound every nonedge above 0.00018. In each unresolved
strict interval the same quadratic checks bound each component of
center and unit normal displacement by 0.00001 from the matching
reference pose, choosing the congruent complement when needed. A rotation
between two unit normals moves a point at unit radius by their chord
distance. The change in any pair distance is at most 4√2 × 0.00001,
below the available 0.00008 margin. The two graphs differ at 3–13
and 3–9. Reflecting the complement of {3, 6, 8} about the exact rational
line through center 6 of round 12 recovers the known switch with certified
minimum gap at least 4.999589 × 10⁻⁹. This check uses the stored separating
directions on the exact reflected poses.

The strict cover uses 370 intervals and 5,168 witnesses. The nominal
polygon cover uses 532 intervals and 7,415 witnesses. Coarse subdivision
left undecided intervals at higher perturbation budgets. Refining
unrecognized cuts and adjusting the inset for interior points gave
[414 intervals and 5,774 witnesses](../runs/r43b_replay/result.json)
at 0.025. This is a certified allowance, with no maximality claim.

## Reproduction

From the puzzle root with the locked environment, check the archived
proofs and unit tests.

```sh
export PYTHONPATH=experiments/r43b:experiments
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 BLIS_NUM_THREADS=1
.venv/bin/python experiments/r43b/verify43.py
.venv/bin/python experiments/r43b/replay43.py
.venv/bin/pytest -q tests/test_switch43.py
```

To regenerate all eight runs, use the same environment in a disposable
checkout where the r43b output directories are absent. The recorded
runs used 42.05 CPU seconds. The first sweep is numerical exploration.

```sh
for step in sweep43 cover43 area43
do
    .venv/bin/python "experiments/r43b/$step.py"
done
.venv/bin/python experiments/r43b/verify43.py --record
.venv/bin/python experiments/r43b/robust43.py
.venv/bin/python experiments/r43b/refine43.py
.venv/bin/python experiments/r43b/replay43.py --record
```
