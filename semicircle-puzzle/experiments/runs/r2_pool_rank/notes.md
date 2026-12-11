# r2_pool_rank

- Hypothesis: H6: ranking distinct local minima by their official-tolerance radius beats the public record
- Method: official-tolerance ranking of pooled local minima
- Seed: n/a
- Solver revision: uncommitted:9540fdaf851a; kernel c
- Source: random initial state

## Outcome

- candidate.json: officially valid True, radius 2.948531491003093, strict status overlapping, smallest clearance -0.000975091353427637, largest true overlap area 9.980498638994265e-07

## Observations and failure modes

Screened 150 pooled states with a 10-round tolerance polish and verified the best ten with the judge. The best verified state reached 2.948531491, above the incumbent 2.948530719: no pooled state beats our own basin under the official criterion. All 150 screened states have the same contact census (6 arc-arc, 20 arc-flat, 4 flat-flat), so the pool is one basin and not a set of basins.

## Next hypothesis

Give flat-edge contacts a lower area target than arc contacts, because six-decimal rounding changes their intersection area by more than the tolerance itself, and let the tolerance hop continue from the current penetration depths instead of restarting from strict feasibility.
