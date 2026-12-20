# Round 26 — Coupled integer motion

Use [the previous closing snapshot](leaderboard_r25_end.json) as the
opening snapshot. Target 2.9485269238856113. No public seeds.
Use the same SHA-256 and frame files as [round 25](round25.md).

1. At half-width seven, contact cuts should still have sufficient
   power to exclude simultaneous 45-coordinate changes. Generate
   rational checks at frames 172, 229, 345 and the incumbent. Four
   single-thread tasks, 90 CPU seconds each, including a fallback
   to width four on failure. Deterministic. Budget the replay separately.
2. Use combinations of contact prices to bound integer displacements
   after removing common translations and accounting for rotation.
   Hypothesis: small projected lattice widths let a branching solver
   close even the previously expensive incumbent neighborhood.
   Use all four frames, a relaxed positive control at 2.948526931600
   and a deterministic cap of 600 CPU seconds for design, search
   and replay. A surviving relaxation point is only a proposal.
3. Search for an independent improvement with all actual supports
   released, conditioning on common angle or on a small number of
   relative motions. Three pilots 2601 to 2603 for the three rejected
   frames in order, 180 wall seconds per pilot on one thread,
   120 CPU seconds shared preparation. Try wider boxes than in
   the proof or change the orientation anchor. Recheck survivors.
   No proof claims from heuristic searches.

Record censored tests and failures. Verify the best retained file with
the pinned scorer and audit. No duplicate submission. Stop for the
two-round plateau gate on no gain.
