# r3_push_witness

- Hypothesis: Round 3: the round-2 pipeline applied to the public witness basin, which has 6.34e-6 of slack above its robust ceiling
- Method: full-tolerance polish and official lattice refinement
- Seed: n/a
- Solver revision: uncommitted:56f5eb078182; kernel c
- Source: solutions/published_rorz.json

## Outcome

- No candidate file and no search summary: see run.log for the outcome.

## Observations and failure modes

The round-2 pipeline applied to the public witness basin. Continuing the tolerance polish from the witness file's penetration depths gave 2.948528804, worse than the file's own 2.948526924: our pipeline does not transfer to that basin.

## Next hypothesis

Search for a basin whose strict radius is at most 2.948685 with a realised tolerance gain of at least 1.6e-4. The strict radius is the quantity that can be measured reliably; the gain is the tie-breaker. No reliable ceiling exists for either known basin.
