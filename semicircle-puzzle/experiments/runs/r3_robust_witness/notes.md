# r3_robust_witness

- Hypothesis: n/a
- Method: rounding-robust tolerance ceiling
- Seed: n/a
- Solver revision: n/a; kernel n/a
- Source: solutions/published_rorz.json

## Outcome

- No candidate file and no search summary: see run.log for the outcome.

## Observations and failure modes

Margin polish with one fixed penetration per contact, intended as a ceiling. It does not converge (14 to 15 of 30 contacts violate their margin after 200 outer iterations) and the rounded state has a largest area of 7.5e-6 to 7.8e-6, so the radius it reports is not a ceiling. The ceiling estimate was withdrawn.

## Next hypothesis

Search for a basin whose strict radius is at most 2.948685 with a realised tolerance gain of at least 1.6e-4. The strict radius is the quantity that can be measured reliably; the gain is the tie-breaker. No reliable ceiling exists for either known basin.
