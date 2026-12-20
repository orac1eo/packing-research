# Round 23 — P0 joint support and orientation search

The [opening standings](leaderboard_r23_start.json) show 2.9485269238856113
in first place, 2.948526931599013 in second and third. The incumbent is
the independent round 15 grid with SHA-256
3faebd23c6622d197451d67bc3d89936f50b5b1c1283bd00702fc69b5aed6399.
Use revision d8b5d61, the independent round 9 B state, round 15 and
subsequent orientation banks, round 17 fits and round 21 controls.
Do not use coordinates of public entries as seeds.

* A. A radius from a three-center support may distinguish promising
  angular frames by matching the circumradius of integer centers 2, 5,
  11. Test the incumbent and the public leading scalar as diagnostics.
  Estimate coincidences with nearby radii. Use one independent worker,
  deterministic, up to 360 CPU seconds. Save a shortlist for search.
  No identity or uniqueness claim and no candidate generation.
* B. Project the contact fit onto the joint blocks of round 22 across
  multiple orientations. Compare with a full correction at matched
  settings, recover the old grid at its own cutoff and record rejection
  counts. Deterministic calibration and ranking, up to 240 CPU seconds.
* C. Search new joint center assignments and tilt choices using block
  screening or the full integer extension when cheaper. Six deterministic
  shards 2301 through 2306 with 300 wall seconds each, one thread per
  shard. Test changes of 2 and 11 as well as the moving supports. Include
  new frame rankings or assignments beyond the original lists.
* D. Deepen the search in selected frames of A or B using an enlarged
  fit or shifted reference. Two deterministic pilots 2311 and 2312 of
  up to 240 wall seconds each. Allow a shared 240 CPU seconds to prepare
  banks for C and D. Each run can stop early on exhaustion.

Save manifests before launch, use independent output directories, and
log cumulative counts and timeouts. Verification is separate. Validate
and independently audit retained improvements and rerun before public
preflight. Submit only a new, better, verified file if credentials are
available. Report before the next bounded round.
