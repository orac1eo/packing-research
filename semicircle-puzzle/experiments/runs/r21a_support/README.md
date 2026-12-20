# Two competing supporting triangles

Run from the puzzle root with the round 15 pool and round 19 fit installed.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=.cache/r14-geometry:experiments:experiments/r14b:experiments/r15:experiments/r17b:experiments/r19 .venv/bin/python experiments/r21/support.py
```

Add `--save` to regenerate the records. The final scan used 11.27 CPU seconds.
Three development runs used 22.68 CPU seconds. Allow 45 CPU seconds in
total including preliminary checks. No packing was generated or submitted.

## Geometry

Indices start at zero. For each integer shift of body 5 in the declared
window, the triangle of centers 2, 5 and 11 is acute. Its circumcenter
lies inside it. The three points one unit farther along the radii all
lie on the corresponding arcs. They form a homothetic acute triangle,
so any containing disk has radius at least the circumradius plus one.
The disk of this radius contains those three full unit disks. Integer
cross products give the rational circumcenter and squared circumradius.
The round 12 Taylor bounds certify radial membership and, for inward
facing bodies, containment of the diameter endpoints. Printed radii are
approximate. The threshold comparison uses squared integers.

Of 66,049 shifts, 33,019 beat the target on this triple. All pass walls
1, 8 and 9 at that center. All fail wall 0 there. Replacing 5 by 0 in
the triangle argument gives a stronger obstruction independent of the
container center. Bodies 2, 0 and 11 at their incumbent poses require
radius at least approximately 2.948526926810043. Thus moving 5 alone
cannot beat the opening leader, even with arbitrary recentering.
This geometric bound applies while the three radial points remain in
their arcs and their centers stay fixed. It is local to this support.

## Linear projection

The round 19 linear constraints at bank index 37611 keep the incumbent
angle difference of 3 and 0. Companion coordinates may vary continuously
by 1,200 microsteps each. At each integer horizontal shift, two linear
programs find the vertical interval. Ranking each surviving integer pair
by maximum common stress-weighted slack on the other moving rows yields
576 triples of displacement and slack in `projected.json`. All pass the
exact core screen. Pair feasibility and nonlinear containment remain open.

For the top seven shifts a second objective minimizes the largest absolute
companion change in microsteps of position or angle. The shift (1, 0)
needs only 1.034 in this relaxation, compared with 515.4 for (68, 2)
despite nearly identical slack. This favors (1, 0) for a local search.
These displacement estimates depend on the tangent model.
