# Round 43 — Moving two conflicting contacts and changing the graph

The [opening standings](leaderboard_r43_start.json) give a leading
score of 2.9485269238856113. Our [accepted round 40 grid](../solutions/round40_official.json)
scores 2.9485269315990124, second of 52. Keep its bytes unless a
verified independent improvement survives. The starting data are
the two independent round 35 stationary branches, the round 40 banks,
the round 41 ranks and the two alternate center sets recovered in
round 42. No public poses. Angles are in radians. Grid increments are
in millionths of length and microradians. Indices start at zero.

* A. Test if moving both (4,10) and (12,14) in the alternate graph
  produces better completions than targeting (9,14) alone. Compare
  the same ranked inputs, shell radius and screening limits with
  different contact priorities. Include the known rejection and a
  positive control. Deterministic, up to 120 CPU seconds for design
  and controls, two paired workers 4301 and 4302 up to 300 wall
  seconds each. Compare common prefixes and count both complete
  leaves and valid grids.
* B. Test for new contact graphs through partial reflections of
  subsets about radial lines through the enclosure center. Vary the
  axis as well as the subset. Characterize the available switches
  using pair conflicts, test recovery of the known partial switch and
  check any new branch. One deterministic worker up to 320 CPU seconds.
* C. Test whether a missing discrete angular constraint, a curvature
  approximation or the handling of residual slack underweights promising
  assignments. Measure model errors against direct areas on controls.
  Allow 230 CPU seconds of deterministic diagnostics and preparation.
* D. Search the most promising revised integer assignments on both
  graphs, with particular attention to regions omitted by the previous
  metric or ranking. Four deterministic pilots 4311–4314, up to 300
  wall seconds each, and up to 120 CPU seconds for comparisons.

Register each run before enumeration. Record partial and failed
experiments. Exact claimed exclusions must state their model and
range. Validate the serialized file with the pinned CLI, an independent
audit and a signed-angle check before promoting an improvement.
Recheck the public standings at the close. Submit only a new verified
improvement when authorized credentials are available.
