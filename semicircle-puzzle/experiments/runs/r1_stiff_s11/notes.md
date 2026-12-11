# r1_stiff_s11

- Hypothesis: H3: the soft-start schedule is necessary (stiff-start ablation)
- Method: stiff-start
- Seed: 11
- Solver revision: uncommitted:9d3b7084351f; kernel c
- Source: random initial state

## Outcome

- candidate.json: officially valid True, radius 2.9657890450851347, strict status strict, smallest clearance 4.1892657711264894e-06, largest true overlap area 0.0
- Search: 9003 steps, 9004 relaxations, 40 checkpoints, best proxy 2.9656609595040866, wall 300.0 s, cpu 280.0 s

## Observations and failure modes

Executed about twice as many steps thanks to cheaper relaxations but stalled at higher radii: a stiff first stage cannot resolve the large overlaps of a perturbed packing.

## Next hypothesis

Search directly under an official-tolerance proxy (type-aware penetration allowances inside the relaxation) so that basins are ranked by the criterion they are finally judged by.
