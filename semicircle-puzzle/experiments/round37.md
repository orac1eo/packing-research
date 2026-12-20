# Round 37 — Compare completions of the same five printed centers

The [opening](leaderboard_r37_start.json) has first place 2.9485269238856113
and our accepted grid 2.948526931599013. The server also rejected
[the alternate near miss](runs/r36b_replay/server_validation.json).
Use no external poses.

* A. Holding the printed core exactly constant across the two branches
  may reveal which branch has room for a completion. Measure the common
  core costs and tilts in both directions. Use the round 36 and round 23
  banks and the round 15 incumbent as a control. Deterministic, up to
  120 CPU seconds for ranking, diagnostics and recovery.
* B. Compare matched searches on both graphs at a tighter threshold
  with corrected center or angle choices. Use the common assignment
  bank of A. Six workers, seeds 3701 through 3706, at most 210 wall
  seconds each. Retest full polygon areas on all complete leaves.
* C. Can a coordinated repair of frame 9353 clear the official overlap
  while retaining the radius gain? Use only the independent round 36
  failure and the round 15 file as a control. Up to 230 CPU seconds
  on one worker. Deterministic or seed 3721.

Use the official scorer for every retained grid, the CLI for the final
files, and run the independent audit. Allow 60 CPU seconds for replays.
Only verified improvements may advance to the server.
