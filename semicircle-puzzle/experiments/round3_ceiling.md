# Round 3 analysis: the tolerance gain, and a ceiling that does not exist

Date: 2026-12-11.  Analysis and two search experiments.  Runs `r3_ceiling_ours`,
`r3_ceiling_witness`, `r3_robust_ours`, `r3_robust_witness`, `r3_push_witness`,
`r3_push_witness_t99`, `r3_anneal_ours`, `r3_anneal_ceiling_ours`, `r3_anneal_ceiling_witness`.

**The ceiling numbers of the first version of this note are withdrawn.**  They came from a polish
with one fixed penetration margin per contact, and that polish does not produce a feasible state, for
a reason given in section 3.  What survives is in section 1; section 4 records what the two search
experiments actually achieved.

## 1. What is established

| Quantity | Our basin | Public witness basin |
| --- | --- | --- |
| Strict radius, polished at margin `5e-6` and lattice refined | 2.948693367 | **2.948684800** |
| Best officially valid radius known | 2.948528980 | 2.948526924 |
| Tolerance gain actually realised | 1.644e-4 | 1.578e-4 |

- **Under identical settings the witness basin is the better basin**, by `8.6e-6` in the strict
  radius.  The round-1 statement that our construction is strictly smaller compared our
  lattice-refined candidate with an unrefined polish of the witness basin (`2.948719`, margin
  `2e-6`, no lattice refinement); it is corrected here and in the paper.
- **Our basin gains more from the tolerance** (`1.644e-4` against `1.578e-4`), which is why the
  two basins end up `2.1e-6` apart instead of `8.6e-6`.
- **The penetration allowed for a `1e-6` area is a geometric fact, for a fixed contact geometry:**
  about `5e-7` for a parallel flat contact, `6.5e-5` for an arc--flat contact, `8.3e-5` for an
  arc--arc contact, and `7e-4` to `1e-3` for a corner contact, where the area grows like the
  square of the penetration.

## 2. The additivity measurement and its caveat

Relaxing each contact alone to the penetration at which the official area reaches `1e-6` and
summing the thirty radius drops gave the same number as relaxing all contacts at once, to within 1 %
in both basins (`1.7208e-4` against `1.7261e-4`, and `1.7110e-4` against `1.7242e-4`).  Both
numbers come from margin-based polishes, so they share the defect of section 3: they are consistent
with additivity but they do not establish it.  A valid test would relax the *areas* directly, which
needs area gradients that this workspace does not have.

## 3. Why a fixed per-contact margin cannot give a ceiling

The first version of this note computed a "full ceiling" and a "robust ceiling" by polishing with one
fixed margin per contact (`-(delta_k - 1.5e-6)`, `delta_k` being the penetration at which that
contact reaches `1e-6`).  That state is not feasible:

- the polish does not converge: with 200 outer iterations and 1000 inner iterations, 14 of 30
  contacts in our basin and 15 of 30 in the witness basin still violate their margin by up to
  `3.3e-8` (`polish_converged: false` in `report.json`);
- more importantly, **the allowed penetration is only valid for the geometry it was computed for, and
  the polish changes the geometry.**  A margin computed for a corner contact (`1e-3` of penetration
  for a `1e-6` area) is far too generous once that contact has become flat-like: the same
  penetration then corresponds to an area of `7.5e-6`.  The rounded states of both "ceilings" have a
  largest area of `7.5e-6` to `7.8e-6`, seven times the tolerance.

Repairing such a state is expensive: annealing from it back into the feasible set lands at
`2.948536170` in our basin and `2.948528221` in the witness basin, both worse than the candidates
we already had.  The efficient `98 %` and `94.6 %` figures, and the "0.71e-6 above the ceiling" and
"6.34e-6 above the ceiling" statements, are therefore withdrawn.

A ceiling would have to be computed with the area constraints themselves, re-measured as the
geometry moves -- which is what the round-2 tolerance polish does, and what makes it produce feasible
states.  That polish gives an achievable point, not a bound, so **we currently have no reliable
estimate of how much tolerance gain is left in either basin.**

## 4. What the two search experiments achieved

- **Rounding search (simulated annealing over the six-decimal grid).**  Starting from our submitted
  candidate, 300 s and 16,956 trials (acceptance 20 %) lowered the officially valid radius from
  `2.948529101` to `2.948528980` (`r3_anneal_ours`).  The search works and keeps the state
  feasible; the gain is small because our candidate is already close to what the pipeline can reach.
- **The round-2 pipeline on the witness basin.**  Continuing the tolerance polish from the witness
  file's penetration depths gave `2.948528804` and `2.948528839`, both *worse* than the witness
  file's own `2.948526924` (`r3_push_witness`, `r3_push_witness_t99`).  Our pipeline does not
  transfer to that basin.

## 5. Consequence for the search

With no ceiling available, the only quantities that can be compared across basins are the strict
radius and the gain actually realised.  The witness basin beats ours by `8.6e-6` in the strict
radius and loses `5.8e-6` in the gain.  A basin with the witness's strict radius and our gain would
score about `2.948684800 - 1.644e-4 = 2.9485204`, which is `6.5e-6` below the record.  So the
target for a new basin is concrete: **strict radius at most `2.948685` with a tolerance gain of at
least `1.6e-4`**, and the search should be run on the strict radius, which is the quantity we can
measure reliably, with the gain as a tie-breaker.
