# Round 45 — Recombine geometries and diagnose missed integer solutions

The two-hour campaign starts on 29 December 2026 at 11:56 UTC.
The [opening board](leaderboard_r45_start.json) lists the leader at
2.9485269238856113 and the independent [round 40 entry](../solutions/round40_official.json)
second of 52 at 2.9485269315990124. The primary goal is to lower
the official score. Strict feasibility is a separate metric.
No public seed. No manuscript work during the campaign.

* A. Align the 31-contact numerical fits of round 44 to the 30-contact
  strict witnesses of round 36 and exchange the parts where neighbors
  differ. Test temporarily preserving shared contacts against free
  relaxation. Expect an additional graph with a smaller continuous
  radius than the 31-contact family. Seeds 4501 and 4502. Up to two
  single-process pilots of 300 wall seconds plus 200 diagnostic CPU
  seconds, including alignment. Validate the best distinct survivor.
* B. Independently audit the integer solver's residual cuts on archived
  historical layouts. Test whether a specific modeling assumption
  excludes promising grids and demonstrate a measurable blind spot
  or a matched negative control. Deterministic, up to 380 CPU seconds
  on one worker, with one further 300 wall second pilot if helpful.
* C. Test if near-target misses are tilted by curvature along the two
  weak modes. Reconstruct direct polygon errors, estimate the relation
  between the printed center costs and shell feasibility, and compare
  the measured errors to the current screens on known grids. Up to
  240 CPU seconds for deterministic diagnostics.
* D. Search the two independent round 35 geometries near the leader
  with a revised integer completion window. Target overlooked high
  residual vectors or windows favored by C. Four workers, seeds
  4531–4534, at most 480 wall seconds each, with 180 CPU seconds
  shared for comparisons. Compare on common controls. Preserve every
  improvement and separately log rejections.

Register scripts, hash inputs, record timing and replay exact retained
JSON through the pinned CLI and independent audit. Use signed angles.
Check standings before and after this round. Use public validation and
the verified submission queue for a genuine improvement. Report each
round before moving on. The user time window ends at 13:56 UTC.
