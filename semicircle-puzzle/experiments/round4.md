# Round 4 pilot

Baseline revision f042664. Use the pinned scorer and a single numerical thread per
process. No public packing seeds. Compare the best official score of serialized
placements and report strict feasibility separately. For comparisons inside an
arm use the same inputs, seed and budget. The small pilot is exploratory.

Codex coordinated this round with three gpt-6.2-sol agents. Numerical work runs
locally on an Intel Core i7-10510U with eight visible logical CPUs. The public
leaderboard read at 11:34 UTC on 2026-12-11 showed 49 entries, first place at
2.9485269238856113 and our accepted round-2 file in fifteenth at
2.948529100731733.

* A. A graph-diverse shortlist from the two stored pools of seeds 43 and 44
  will yield a lower verified score than selecting by proxy alone. Allow 300 s
  for deterministic graph screening and up to 120 s per shortlist for identical
  refinement. Save the best representatives' original states for reproduction.
* B. Starting from our strict round-1 file, directed perturbation of adjacent
  shapes will find more distinct competitive contact graphs than random kicks.
  Seed 401, 120 s per method. Compare verified radius and contact graph against
  the starting point. Report any gain in diversity independently of the score.
* C. Coordinated lattice moves starting from the locally valid round-3
  annealed file will beat ordinary grid annealing at the same area cap
  (0.996e-6). Seed 402, 120 s per method. Record both best scores, including
  a tie with the starting point. A valid score below the incumbent at this cap
  is a local milestone. The stricter server check determines eligibility to submit.

For a candidate to advance, verify its exact file and independent audit. A
strictly improved score under the same conditions or a reproducible new
competitive contact graph merits a local checkpoint. Keep failed runs in
the ledger. Report this round before any further round.
