# r1_default_s13

- Hypothesis: H1: from-scratch basin hopping reaches a strictly feasible packing below 2.95
- Method: default
- Seed: 13
- Solver revision: uncommitted:9d3b7084351f; kernel c
- Source: random initial state

## Outcome

- candidate.json: officially valid True, radius 2.961780325128791, strict status strict, smallest clearance 3.9613443476929624e-06, largest true overlap area 0.0
- Search: 5274 steps, 5275 relaxations, 21 checkpoints, best proxy 2.9616814660392454, wall 300.0 s, cpu 280.8 s

## Observations and failure modes

Did not reach the deep basin within 300 s at the concurrent throughput of about 19 relaxations per second. The void-reinsertion move is a large perturbation in a dense packing and most of its trials are rejected.

## Next hypothesis

Search directly under an official-tolerance proxy (type-aware penetration allowances inside the relaxation) so that basins are ranked by the criterion they are finally judged by.
