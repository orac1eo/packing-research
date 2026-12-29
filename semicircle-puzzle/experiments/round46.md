# Round 46 — Collective releases, support geometry and integer enumeration order

The opening board is the [round 45 close](leaderboard_r45_end.json).
The independently generated [round 40 file](../solutions/round40_official.json)
is the score control. Use no public poses. The objective is a numerical
improvement that passes both the pinned and live official checks.

* A. Recombine the 28-pair round 45 fit with the round 36 and round 44
  geometries. Compare collective changes to the opposed pairs against
  the previous single releases. Seeds 4601 and 4602. Two pilots of 480
  wall seconds, up to 280 CPU seconds for diagnostics, slow fitting and
  print validation. Test if the new basin produces a third numerical
  family within 0.0005 of the best continuous radius.
* B. Test the discrete support of the enclosing circle independently of
  the 31-dimensional shell. Identify which wall triples are geometrically
  possible near a candidate radius, and measure their usefulness for
  filtering or prioritizing independent integer tasks. Use known printed
  controls before applying to the public numerical target. No competitor
  coordinates, no external data. Deterministic, up to 650 CPU seconds on
  one worker. A useful filter should retain the control at its own radius.
* C. Compare search orders from reducing the primal basis and reversing
  the reduced dual basis. Test equality of uncapped decoded leaves on
  archived controls and measure work on a fixed sample of both schedules.
  Expect at least 1.5 times as many tasks per second at a wide residual
  radius. Up to 350 CPU seconds of diagnostics including compiler tests.
* D. Apply the selected search order in wide windows and unvisited regions
  on both round 35 branches. Assign more budget to directions in which
  historical incumbents were lost. Seeds 4631–4634, four single-process
  pilots up to 600 wall seconds each. Test if better coverage yields any
  new legal layouts below the round 40 score. Preserve failures.

Keep the geometry and the competition metric separate. Register all
manifests and input hashes before execution, validate retained prints,
check standings and report all arms before continuing. End user-directed
work by 13:56 UTC.
