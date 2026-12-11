# r1_h4_precision

- Hypothesis: H4: tolerance-aware polish and lattice refinement lower the official radius
- Method: strict lattice refinement; official-tolerance polish with per-pair allowances; official lattice refinement
- Seed: n/a
- Solver revision: uncommitted:37348504fbbf; kernel c
- Source: experiments/runs/r1_kickonly_s11/candidate.json

## Outcome

- strict.json: officially valid True, radius 2.9486927369055542, strict status strict, smallest clearance 2.1461984411885737e-08, largest true overlap area 0.0
- No candidate file and no search summary: see run.log for the outcome.

## Observations and failure modes

The strict lattice refinement removes the clearance margin of the polished state. The tolerance polish saturates the official area limit but its per-pair areas oscillate by a few percent between rounds, so the kept candidate is the best rounded state that the judge accepts.

First attempt. The official-tolerance part crashed after the polish because the runner unpacked the polish result as three values (ValueError); the strict result of this attempt is identical to the rerun r1_h4_precision_v2, which fixed the unpacking.

## Next hypothesis

Search directly under an official-tolerance proxy (type-aware penetration allowances inside the relaxation) so that basins are ranked by the criterion they are finally judged by.
