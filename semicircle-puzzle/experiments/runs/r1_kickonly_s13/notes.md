# r1_kickonly_s13

- Hypothesis: H2: the void-reinsertion move is necessary (kick-only ablation)
- Method: kick-only
- Seed: 13
- Solver revision: uncommitted:9d3b7084351f; kernel c
- Source: random initial state

## Outcome

- candidate.json: officially valid True, radius 2.9635088767347812, strict status strict, smallest clearance 4.1152209785065745e-06, largest true overlap area 0.0
- Search: 4362 steps, 4363 relaxations, 36 checkpoints, best proxy 2.9634187119370887, wall 300.0 s, cpu 281.7 s

## Observations and failure modes

Reached the deep basin in two of three seeds; the remaining seed stalled near 2.9635. Kick moves are cheaper than reinsertion and perturb fewer shapes.

## Next hypothesis

Search directly under an official-tolerance proxy (type-aware penetration allowances inside the relaxation) so that basins are ranked by the criterion they are finally judged by.
