# r2_hop_full_s51

- Hypothesis: H8: a longer tolerance-landscape hop from our best official candidate at the full tolerance target reaches an official radius below 2.9485290
- Method: tolerance-landscape basin hopping with small kicks
- Seed: 51
- Solver revision: uncommitted:34443f04e51d; kernel c
- Source: solutions/round1_official.json

## Outcome

- candidate.json: officially valid True, radius 2.9486820069204573, strict status overlapping, smallest clearance -7.127043660792864e-07, largest true overlap area 6.999944660535452e-08
- Search: 122 steps, n/a relaxations, 1 checkpoints, best proxy 2.948531166311146, wall 1203.1 s, cpu 1221.5 s

## Observations and failure modes

The hop navigates by the unrounded polished radius, which is better than what survives rounding. At 0.99e-6 the checkpoint repair produced only 2.948682; at 0.98e-6 the hop reached 2.948531178, above the incumbent. Restarting the polish from strict feasibility after every kick is weaker than continuing from the current depths.

## Next hypothesis

Give flat-edge contacts a lower area target than arc contacts, because six-decimal rounding changes their intersection area by more than the tolerance itself, and let the tolerance hop continue from the current penetration depths instead of restarting from strict feasibility.
