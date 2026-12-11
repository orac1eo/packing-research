# Round 2: predeclared before execution

Date: 2026-12-11.  Fixed evaluator: pinned scorer `78a78626f098cd236f3a09bb2cb242f72951599d`,
six-decimal rounding, official validity as the primary metric, strict geometric status recorded
separately.  Predeclaration is written before any round-2 code is executed.

## Starting evidence (leaderboard read 2026-12-11 16:25, snapshot `experiments/leaderboard_2026-12-11.json`)

- 49 entries.  Our `solutions/round1_official.json` (`2.9485307190661834`) is rank 16.
- Rank 1 is `2.9485269238856113`; the public witness's own submitted score is `2.948526966725367`
  (rank 4).  Ranks 1-15 all lie in
  `[2.948526924, 2.948529979]`, a band of `3.1e-6`: the top of the board is one basin polished
  under the official tolerance.
- Our basin is strictly better than the witness basin (`2.948692737` against `2.948719`) but gains
  less from the tolerance (`1.620e-4` against `1.921e-4`).  The gap to rank 1 is therefore a
  tolerance-exploitation gap, not a strict-radius gap.
- The area bound `sqrt(7.5) = 2.7386127875` would need packing density 1 and is not a target;
  see the attainability note at the end of this file.

## Hypotheses

| ID | Falsifiable statement | Method | Start | Seeds | Expected observation | Budget |
| --- | --- | --- | --- | --- | --- | --- |
| H6 | Among the distinct local minima that from-scratch kick-only hopping visits, at least one has an official-tolerance radius below the public record `2.9485269238856113`. | Basin hopping that pools every distinct relaxed minimum below a proxy threshold; every pooled state is polished under the official tolerance and ranked by that radius; the best few are verified with the judge. | Uniform random state | 41, 42, 43, 44 | An officially valid candidate below `2.9485269238856113`. | 600 s per seed, then 900 s of ranking |
| H7 | Using the full tolerance (target `0.99e-6` instead of `0.96e-6`) with more polish rounds and a longer lattice refinement lowers our basin's official radius by at least `2e-6`. | Tolerance polish at the higher target, continued from the incumbent's penetration depths, then official-criterion lattice refinement with 300 sweeps. | `solutions/round1_official.json` | deterministic | Official radius at most `2.9485287`. | 600 s |
| H8 | A longer tolerance-landscape hop from our best official candidate, run at the full tolerance target, reaches an official radius below `2.9485290`. | Round-1 tolerance hop with a 1200 s budget and target `0.99e-6`. | `solutions/round1_official.json` | 51, 52 | Official radius below `2.9485290`. | 1200 s per seed |
| H9 | The tolerance gain of a basin is explained by its contact-type census: fewer flat-flat contacts and more arc contacts give a larger gain, and our three round-1 strict candidates are one basin that differs from the witness basin. | Contact-graph census and labelled graph isomorphism over the H6 pool, the round-1 candidates and the public witness. | existing candidates | n/a | Positive rank correlation between arc-contact count and gain; round-1 seeds 11, 12, 21 mutually isomorphic, witness not isomorphic to them. | analysis only |

H6 is the main arm.  H7 and H8 attack the same gap from the exploitation side and are cheap.

## Amendment before execution (no round-2 experiment had been started)

H7 was first written with the start `solutions/round1_strict.json`.  That would have measured a
single polish in isolation, which round 1 already measured at `2.948537662` after lattice
refinement, and the first polish round pushes any start back to strict feasibility.  The start was
therefore changed to the incumbent official candidate and the polish continues from that state's
penetration depths (`semipack.tolerance.tolerance_polish(..., margins=...)`).  The falsifiable
statement and the expected observation are unchanged.
A candidate is retained only if it is officially valid; strict status is recorded separately.

## Run IDs

`r2_pool_s{41,42,43,44}`, `r2_pool_rank`, `r2_push_full`, `r2_hop_full_s{51,52}`, `r2_contacts`.

## Attainability note (not a hypothesis, recorded so that later rounds do not chase it)

The area bound `R >= sqrt(15/2)` assumes density 1.  Pairing semicircles into unit disks in a
hexagonal lattice gives planar density `pi/(2*sqrt(3)) = 0.9069`, which would correspond to
`R = 2.876` for 15 semicircles if boundary effects were negligible; boundary effects can only
make the finite optimum larger.  Our construction has density `7.5/R^2 = 0.863`.  No hypothesis
of this round targets `2.74`.
