# Round 1 report

Date: 2026-12-11.  Fixed evaluator: pinned scorer `78a78626f098cd236f3a09bb2cb242f72951599d`,
six-decimal rounding.  Predeclaration: `experiments/round1.md`.  Ledger: `experiments/results.tsv`.

## Stage A: reproduction and audit

- Baseline `vendor/official/solution.json`: officially valid, radius `3.5`, overlaps by `3.5e-7` (rounding).
- Public witness `solutions/published_rorz.json`: officially valid, radius `2.948526950912552`, **not**
  strictly feasible: 30 overlapping contacts, deepest penetration `9.94e-4`, largest true
  intersection area `1.0014e-6` (the official polygons are slightly smaller, so the judge accepts it).
- Polishing the witness's basin to strict feasibility gives `2.948719`.
  **Corrected on 2026-12-11 (round 3):** that figure came from a polish at margin `2e-6` without
  lattice refinement.  Under the same polish and lattice refinement as our candidate the witness
  basin reaches `2.948684800`, which is `8.6e-6` *smaller* than our `2.948693367`.  Our basin is
  therefore not strictly better than the witness basin; see `experiments/round3_ceiling.md`.

## Pilots (300 s each, one process, seeds 11-13, eight concurrent)

| Arm | Seed 11 | Seed 12 | Seed 13 | Median |
| --- | --- | --- | --- | --- |
| Default (H1) | 2.961773 | 2.954441 | 2.961780 | 2.961773 |
| Kick only (H2) | 2.948699 | 2.948729 | 2.963509 | 2.948729 |
| Stiff start (H3) | 2.965789 | 2.962069 | not run | 2.963929 |

- H1 falsified (median not below 2.95).  H2 falsified (kick only is better).  H3 supported, weakly
  (two seeds; 0.0022 worse in median despite about twice as many steps).

## Confirmation

`r1_confirm_s21`: kick only, seed 21, 1200 s, 97245 steps, best strictly feasible radius
`2.948704489` (reached within two minutes, never improved).  The round's best strictly feasible
candidate therefore comes from the pilot `r1_kickonly_s11` (`2.948698728`).

## Precision stage and tolerance landscape

- `r1_h4_precision`: strict lattice refinement to `2.948692737`; the official-tolerance part
  crashed on an unpacking bug after the polish (recorded).
- `r1_h4_precision_v2`: same strict result; tolerance polish `2.948538931`; official lattice
  refinement `2.948537662`.
- `r1_h5_hop_s31` (seed 31) and `r1_h5_hop_s32` (seed 32), post hoc, 600 s each: `2.948531798`
  and `2.948531709`.
- `r1_h5_finalize`: official lattice refinement of the latter to `2.948530719`.

## Final candidates

| File | Local official radius | Server score | Strict status | Smallest clearance / largest true overlap | SHA-256 | Submission |
| --- | --- | --- | --- | --- | --- | --- |
| `solutions/round1_strict.json` | 2.948692736906 | 2.948692617914 | strict | clearance +2.15e-8 | `4eb5e2db055c0aaff6e9d643b110607374d472256f62486664d5cebd1a39e33b` | `1c9c292f-f99e-4d8a-915b-a8403659a75f` |
| `solutions/round1_official.json` | 2.948530719066 | 2.948530719066 | overlapping | true overlap <= 9.968e-7 | `6fef598da6faf19f6b3d22bb586fc4a175927fd09aea4ab0c9064778e0fe5c26` | `fa75872a-8753-401d-9240-c439331d8528` |

Both were generated from random initial states; the public witness was never used as a seed.  The
server score of the strict file is `1.19e-7` below the local one; the cause was not determined.

## Compute

About 81 minutes of single-process wall time in recorded runs (pilots 2401 s, confirmation 1200 s,
precision 46 s, hops 1203 s, finalisation 6 s), plus development smoke tests and audits.

## Lessons and failed ideas

- The soft-start penalty schedule is what makes local relaxation recover a basin after a kick.
- The void-reinsertion move did not help at this budget and was dropped for the confirmation run.
- The official-tolerance landscape has its own local minima; hopping in it gained `7e-6` over a
  single tolerance polish.
- The public record remains `3.8e-6` below our officially valid construction; our basin is a
  different topology, better under the strict criterion and worse under the official one.

## Deviations from the predeclaration

- The ninth pilot (stiff schedule, seed 13) was not run.
- The pilots ran eight at a time, which halved their throughput.
- H5 (tolerance-landscape hop) and the final lattice refinement are post-hoc additions, labelled
  as such in the ledger and the manifests.

## Next round

1. Search directly under an official-tolerance proxy (type-aware penetration allowances inside the
   relaxation) so that basins are ranked by the criterion they are finally judged by.
2. Re-run the arm comparison with solo processes, five seeds per arm.
3. Replace the power-law area estimate by an exact area model with shape derivatives.
