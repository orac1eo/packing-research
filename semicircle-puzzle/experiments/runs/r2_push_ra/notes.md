# r2_push_ra

- Hypothesis: H7 variant (post hoc): a rounding-aware per-pair area target keeps the 0.99e-6 trajectory valid after rounding
- Method: full-tolerance polish and official lattice refinement
- Seed: n/a
- Solver revision: uncommitted:a18442ab82d0; kernel c
- Source: solutions/round1_official.json

## Outcome

- candidate.json: officially valid True, radius 2.948531204003764, strict status overlapping, smallest clearance -0.0009638707786179964, largest true overlap area 1.0015764898890234e-06

## Observations and failure modes

Rounding-aware per-pair targets at 0.99e-6. The target of every pair whose rounded area approached the tolerance was lowered each round, which converged to a valid but conservative state (2.948531204). The adaptation is too aggressive; a variant that only relaxes the pairs with slack would be the next attempt.

## Next hypothesis

Give flat-edge contacts a lower area target than arc contacts, because six-decimal rounding changes their intersection area by more than the tolerance itself, and let the tolerance hop continue from the current penetration depths instead of restarting from strict feasibility.
