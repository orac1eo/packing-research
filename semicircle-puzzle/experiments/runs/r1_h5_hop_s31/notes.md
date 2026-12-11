# r1_h5_hop_s31

- Hypothesis: H5 (post hoc, not predeclared): hopping in the official-tolerance landscape finds a lower officially valid radius than a single tolerance polish
- Method: tolerance-landscape basin hopping with small kicks
- Seed: 31
- Solver revision: uncommitted:37348504fbbf; kernel c
- Source: experiments/runs/r1_kickonly_s11/candidate.json

## Outcome

- candidate.json: officially valid True, radius 2.948531798242375, strict status overlapping, smallest clearance -0.0009737538001985897, largest true overlap area 9.819353831623474e-07
- Search: 151 steps, n/a relaxations, 3 checkpoints, best proxy 2.948533708004687, wall 601.2 s, cpu 631.9 s

## Observations and failure modes

Post-hoc addition, not predeclared. Kicks of one or two shapes followed by a fast tolerance polish explore local minima of the official-tolerance landscape, which differ from the strict ones. Seed 31: 151 trials, best 2.948531798. Seed 32: 159 trials, best 2.948531709.

## Next hypothesis

Search directly under an official-tolerance proxy (type-aware penetration allowances inside the relaxation) so that basins are ranked by the criterion they are finally judged by.
