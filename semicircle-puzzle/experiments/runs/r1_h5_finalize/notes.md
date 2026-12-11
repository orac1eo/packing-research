# r1_h5_finalize

- Hypothesis: H5 (post hoc): the best tolerance-hop candidate improves further on the six-decimal grid
- Method: official-criterion lattice refinement of the best officially valid candidate
- Seed: n/a
- Solver revision: uncommitted:cee19a9c6b6b; kernel c
- Source: random initial state

## Outcome

- candidate.json: officially valid True, radius 2.9485307190661834, strict status overlapping, smallest clearance -0.0009740779846561363, largest true overlap area 9.967883782357624e-07

## Observations and failure modes

Lattice refinement of the best hop candidate under the official criterion lowered the radius from 2.948531709 to 2.948530719 with a largest official intersection area of 9.88e-7.

## Next hypothesis

Search directly under an official-tolerance proxy (type-aware penetration allowances inside the relaxation) so that basins are ranked by the criterion they are finally judged by.
