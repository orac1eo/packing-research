# r3_ceiling_witness

- Hypothesis: n/a
- Method: per-contact tolerance ceiling
- Seed: n/a
- Solver revision: uncommitted:fd34da64d4c3; kernel c
- Source: solutions/published_rorz.json

## Outcome

- No candidate file and no search summary: see run.log for the outcome.

## Observations and failure modes

Per-contact measurement of the tolerance gain. The single-contact gains add up to the all-at-once gain within 1 %, but both come from margin polishes and share their defect, so they are consistent with additivity without establishing it. The strict radii under identical settings are the result that stands: the witness basin is 8.6e-6 smaller.

## Next hypothesis

Search for a basin whose strict radius is at most 2.948685 with a realised tolerance gain of at least 1.6e-4. The strict radius is the quantity that can be measured reliably; the gain is the tie-breaker. No reliable ceiling exists for either known basin.
