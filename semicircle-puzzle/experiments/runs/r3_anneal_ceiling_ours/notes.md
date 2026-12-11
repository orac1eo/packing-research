# r3_anneal_ceiling_ours

- Hypothesis: Round 3: a rounding search that accepts uphill moves recovers the slack between the continuous optimum and the best six-decimal state
- Method: simulated annealing over the six-decimal rounding
- Seed: 3
- Solver revision: uncommitted:56f5eb078182; kernel c
- Source: experiments/runs/r3_robust_ours/rounded.json

## Outcome

- candidate.json: officially valid True, radius 2.948536170309711, strict status overlapping, smallest clearance -0.0009927060425846384, largest true overlap area 9.97055882211511e-07

## Observations and failure modes

Annealing from the infeasible margin-polish state back into the feasible set costs about 7.5e-6 of radius and lands worse than the candidate we already had. The state is not a ceiling: the fixed per-contact margins are only valid for the geometry they were computed for, and the polish changes the geometry.

## Next hypothesis

Search for a basin whose strict radius is at most 2.948685 with a realised tolerance gain of at least 1.6e-4. The strict radius is the quantity that can be measured reliably; the gain is the tie-breaker. No reliable ceiling exists for either known basin.
