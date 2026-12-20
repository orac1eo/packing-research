# Round 21 — Support changes and joint contact deficits

The [opening board](leaderboard_r21_start.json) shows rank two,
2.948526931599013 against 2.9485269238856113. Use only the
independent continuous round 9 B state, round 15 grid and orientation
bank, and the round 17 and 19 fitted data. The incumbent hash is
3faebd23c6622d197451d67bc3d89936f50b5b1c1283bd00702fc69b5aed6399.

* A. Keeping the current relative core fixed, there are alternative
  integer positions for center 5 with a supporting radius below the
  leader. Enumerate a bounded window, verify the geometry and report
  how many survive the other wall conditions. Deterministic diagnostic,
  up to 90 CPU seconds. No candidate generation.
* B. Summing simultaneous row deficits in the triangular search can
  reduce nodes and runtime at identical relaxed leaves. Test matched
  original and aggregate cuts on a fixed sample of round 15 frames.
  Include index 37611 as a positive control. Up to 180 CPU seconds,
  one thread, deterministic, including exploratory tuning.
* C. A search centered on a displaced soft mode can find corrections
  missed by a single tangent. Use four signed directions along the
  first two modes. Workers 2101 to 2104 get 270 seconds each on one
  thread. Log rejections, support changes and true radius outcomes.
* D. Test the best competing supports identified in A or compatible
  neighbors in the round 15 bank with a wider integer fit and a
  cutoff excluding identical supporting centers. Two pilots 2111
  and 2112 of 270 seconds each. Use up to 120 CPU seconds in total
  for preparing C and D and testing recovery of the accepted frame.

Use the faster verified branch rule if B confirms it. C and D are
heuristic and may stop early when the specified list is exhausted.
Run verification separately. Repeat improvements, use the CLI and
independent audit, and submit only the best genuinely improved file
after public preflight. Stop and report at the end of this allocation.
