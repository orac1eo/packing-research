# Round 44 — Escape the two known graphs

[Opening standings](leaderboard_r44_start.json) at 17:30 UTC give
2.9485269238856113 for the leader and 2.9485269315990124 for
[our accepted file](../solutions/round40_official.json), second of 52.
Keep this independently generated grid unchanged unless a lower
verified score appears. The McMeekin file is a comparison only.
The user has paused manuscript work until official first place.

* A. Two radial axes. Apply one of identity, reflection in the first
  line, reflection in the second, and their ordered product to each
  body of the independent round 36 strict pair. Test only the final
  conflicts. Look for a third arrangement after allowing overlap
  during construction and relaxing all poses. Compare with one-axis
  controls. Deterministic angle grid and seeds 4401 and 4402, up to
  2 × 300 wall seconds for pilots plus 150 CPU seconds for diagnostics.
* B. Independent starts. Test a different structural family of initial
  layouts from scratch against a matched random control. Search for
  a new competitive basin, tracking the best continuous radius and
  attainable printed scores separately. Seeds 4411 and 4412, up to
  two one-process pilots of 300 wall seconds per seed and 120 CPU
  seconds for diagnostics and validation. No previous layouts as seeds.
* C. Release body identities. Build an alternative packing from a
  dictionary of permitted poses by a finite independent set search.
  Allow several copies of an original shape at different locations
  and no copy of others. Test whether this changes the geometric
  fingerprint after unconstrained polishing. Start from the independent
  round 36 witnesses. Seeds 4421 and 4422, each up to 300 wall seconds,
  with 150 CPU seconds for dictionary tests and comparisons.
* D. Test the best new basins with polygon fitting if their geometry
  is competitive. Also test the incumbent graph pair with a different
  ordering or search window, prioritizing printed configurations
  missed in earlier searches. Aim for an actual lower pinned score.
  Up to four single-process 300 wall second pilots 4431–4434 and
  250 CPU seconds for ranking, checks and diagnostics. Use the
  round 40 banks, the new projected keys or new layouts from A–C.

Record manifests before execution and archive unsuccessful runs. The
continuous screens use angles in radians and unit radii. Recheck all
retained printed candidates with the pinned CLI and independent audit.
Check signed angles and the official service before submission of an
improvement. Record the closing standings and report all four arms.
