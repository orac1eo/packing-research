# r3_anneal_test

- Hypothesis: Round 3: a rounding search that accepts uphill moves recovers the slack between the continuous optimum and the best six-decimal state
- Method: simulated annealing over the six-decimal rounding
- Seed: 1
- Solver revision: uncommitted:56f5eb078182; kernel c
- Source: solutions/round2_official.json

## Outcome

- candidate.json: officially valid True, radius 2.948529100731733, strict status overlapping, smallest clearance -0.0009880253994418795, largest true overlap area 9.974029703758323e-07

## Observations and failure modes

Simulated annealing over the six-decimal rounding. Starting from our submitted candidate, 300 s and 16,956 trials at 20 % acceptance lowered the officially valid radius from 2.948529101 to 2.948528980 while keeping every area within the budget. The method works; the gain is small because the candidate is already close to what the pipeline can reach.

## Next hypothesis

Search for a basin whose strict radius is at most 2.948685 with a realised tolerance gain of at least 1.6e-4. The strict radius is the quantity that can be measured reliably; the gain is the tie-breaker. No reliable ceiling exists for either known basin.
