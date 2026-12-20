# Round 8

The local reference is round7_official.json at 2.948528357075777.
Two arms compare independent geometries. Both use one process, one
numerical thread, a 240-second search limit and the same deterministic
sequence. Exact file scoring and the dense geometric audit follow search.

| Arm | Input | Hypothesis |
| --- | --- | --- |
| A | r7b_contacts/last.json from the seed-44 continuation | Solving the thirty area and eleven boundary conditions jointly will remove the residual that prevented any successful grid projection. |
| B | r7c_contacts/last.json from the round-6 graph | Joint continuous refinement and coordinated changes of rounded poses improve the best accepted and local radii. |

Both arms start with the independently generated round-7 competition
file as the fallback. Minimize the radius using active area and containment
constraints. Estimate the margin between inscribed and true areas for
each pair, then search nearby lattice assignments under linearized
pair and containment constraints. Recheck proposed improvements using
the pinned judge and the dense audit. Keep the continuous diagnostics
separate from serialized scores. No random starts or public coordinates.
