# r1_stiff_s12

- Hypothesis: H3: the soft-start schedule is necessary (stiff-start ablation)
- Method: stiff-start
- Seed: 12
- Solver revision: uncommitted:9d3b7084351f; kernel c
- Source: random initial state

## Outcome

- candidate.json: officially valid True, radius 2.9620691186094854, strict status strict, smallest clearance 4.096248985232171e-06, largest true overlap area 0.0
- Search: 11289 steps, 11290 relaxations, 43 checkpoints, best proxy 2.962044058757411, wall 300.0 s, cpu 281.9 s

## Observations and failure modes

Executed about twice as many steps thanks to cheaper relaxations but stalled at higher radii: a stiff first stage cannot resolve the large overlaps of a perturbed packing.

## Next hypothesis

Search directly under an official-tolerance proxy (type-aware penetration allowances inside the relaxation) so that basins are ranked by the criterion they are finally judged by.
