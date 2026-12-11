# r1_confirm_s21

- Hypothesis: Confirmation of the round-1 winner (kick-only) with seed 21 and a 1200 s budget
- Method: kick-only
- Seed: 21
- Solver revision: uncommitted:247fc503f8b0; kernel c
- Source: random initial state

## Outcome

- candidate.json: officially valid True, radius 2.9487044885143785, strict status strict, smallest clearance 3.596681932770505e-06, largest true overlap area 0.0
- Search: 97245 steps, 97246 relaxations, 26 checkpoints, best proxy 2.9486347413068574, wall 1200.0 s, cpu 1258.0 s

## Observations and failure modes

Reached the deep basin within the first two minutes (2.948704489 at 118 s) and never improved on it in the remaining eighteen minutes. The best soft proxy improved to 2.948635, but the strict polish stayed at 2.948704489, slightly above the best pilot's 2.948699.

## Next hypothesis

Search directly under an official-tolerance proxy (type-aware penetration allowances inside the relaxation) so that basins are ranked by the criterion they are finally judged by.
