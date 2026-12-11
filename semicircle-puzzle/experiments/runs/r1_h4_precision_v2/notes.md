# r1_h4_precision_v2

- Hypothesis: H4: tolerance-aware polish and lattice refinement lower the official radius
- Method: strict lattice refinement; official-tolerance polish with per-pair allowances; official lattice refinement
- Seed: n/a
- Solver revision: uncommitted:37348504fbbf; kernel c
- Source: experiments/runs/r1_kickonly_s11/candidate.json

## Outcome

- strict.json: officially valid True, radius 2.9486927369055542, strict status strict, smallest clearance 2.1461984411885737e-08, largest true overlap area 0.0
- official.json: officially valid True, radius 2.948537662467462, strict status overlapping, smallest clearance -0.0009759341449648947, largest true overlap area 1.0005036809551362e-06
- No candidate file and no search summary: see run.log for the outcome.

## Observations and failure modes

The strict lattice refinement removes the clearance margin of the polished state. The tolerance polish saturates the official area limit but its per-pair areas oscillate by a few percent between rounds, so the kept candidate is the best rounded state that the judge accepts.

## Next hypothesis

Search directly under an official-tolerance proxy (type-aware penetration allowances inside the relaxation) so that basins are ranked by the criterion they are finally judged by.
