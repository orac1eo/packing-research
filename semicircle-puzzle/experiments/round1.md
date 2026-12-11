# Round 1: predeclared before execution

Date: 2026-12-11.  Fixed evaluator: pinned scorer `78a78626f098cd236f3a09bb2cb242f72951599d`,
six-decimal rounding, official validity as the primary metric, strict geometric status recorded
separately.  Every pilot runs in one process with a 300 s wall-clock budget on the same machine
(8 cores, GCC 13.3 compiled kernel).  Seeds are fresh (11, 12, 13); development used seed 1 and 99.

## Stage A: reproduction and audit (completed before the pilots)

- `vendor/official/solution.json`: officially valid, radius `3.5`.
- `solutions/published_rorz.json`: officially valid, radius `2.948526950912552`.
- Independent audits in `experiments/audits/`.  The public witness is **not** strictly
  non-overlapping: its worst pair penetrates by `9.94e-4` with a true intersection area of
  `9.99e-7`, just under the official `1e-6` tolerance.  The baseline overlaps by `3.5e-7` (rounding).
- Polishing the witness's basin to strict feasibility gives radius `2.948719` (margin `2e-6`).

## Hypotheses

| ID | Falsifiable statement | Method | Start | Seeds | Expected observation | Budget |
| --- | --- | --- | --- | --- | --- | --- |
| H1 | From-scratch basin hopping reaches a strictly feasible packing below 2.95. | Default search: soft-start penalty schedule `(1,10,100,1000)`, moves kick/reinsert/flip/shift with weights `(0.3,0.4,0.15,0.15)`, Metropolis temperature 0.004, strict margin `5e-6`. | Uniform random state | 11, 12, 13 | Median best official radius over the three seeds below 2.95. | 300 s each |
| H2 | The void-reinsertion move is necessary for that result. | H1 with kick moves only (weights `(1,0,0,0)`). | Uniform random state | 11, 12, 13 | Median best official radius at least 0.002 above H1. | 300 s each |
| H3 | The soft-start schedule is necessary for that result. | H1 with the stiff schedule `(100,1000)`. | Uniform random state | 11, 12, 13 | Median best official radius at least 0.002 above H1. | 300 s each |
| H4 | The best strict candidate can be pushed below 2.9486 under the official tolerance by a polish that allows type-dependent sub-tolerance penetration, and the six-decimal lattice refinement then lowers the rounded radius further. | Tolerance-aware polishing of the best strict candidate, verified with the official polygons; lattice search on the six-decimal grid. | Best strict candidate of the round | n/a | An officially valid candidate with radius at most 2.9486, every pair's official intersection area below `1e-6`. | Fixed at 600 s |

H2 and H3 are ablations of one component each.  If an ablation is within 0.001 of H1, the simpler
method is preferred.  A candidate is retained only if it is officially valid; strict status is
recorded in its own ledger column.

## Confirmation run

The winning arm (H1 unless an ablation matches it) is rerun with seed 21 and a 1200 s budget to
confirm the result and to produce the final independently generated candidate.

## Run IDs

`r1_default_s{11,12,13}`, `r1_kickonly_s{11,12,13}`, `r1_stiff_s{11,12,13}`, `r1_confirm_s21`.
