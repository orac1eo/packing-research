# r2_pool_s44

- Hypothesis: H6: ranking distinct local minima by their official-tolerance radius beats the public record
- Method: kick-only
- Seed: 44
- Solver revision: uncommitted:d79499ac9716; kernel c
- Source: random initial state

## Outcome

- candidate.json: officially valid True, radius 2.948693041301776, strict status strict, smallest clearance 4.001844009282607e-06, largest true overlap area 0.0
- Search: 25696 steps, 25697 relaxations, 22 checkpoints, best proxy 2.948674072495053, wall 601.2 s, cpu 620.8 s

## Observations and failure modes

Kick-only hopping from random states, pooling every distinct relaxed minimum below a proxy radius of 2.9495. Seeds 43 and 44 reached the round-1 basin (2.948705 and 2.948693 strict); seeds 41 and 42 stalled above 2.953. The pool cap did not work as declared: a full pool only added better states and never removed the worst one, so the pools grew to 6007 and 5517 members and the ranking used the best 150 by proxy radius. The distance-and-orientation fingerprint does not isolate basins: one 600 s run produced 6007 distinct fingerprints.

## Next hypothesis

Give flat-edge contacts a lower area target than arc contacts, because six-decimal rounding changes their intersection area by more than the tolerance itself, and let the tolerance hop continue from the current penetration depths instead of restarting from strict feasibility.
