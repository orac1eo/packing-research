# Round 19 — Search for a score below 2.9485269238856113

The [opening snapshot](leaderboard_r19_start.json) puts our independent
[round 15 grid](../solutions/round15_official.json) second with
2.948526931599013. Use the round 9 B continuous geometry and the
round 15 and 17 projections only. No public coordinates. Reject a
candidate unless its six-decimal file passes the pinned scorer. Repeat
and audit every retained improvement. Seek online validation and one
submission for the best verified improvement.

1. A. Inspect the checkerboard of fixed and mobile contact rows,
   the angle differences and mode costs of previously successful files.
   Deterministic calibration up to 240 CPU seconds. Expect at least
   one systematic loss from the current weighting or frame selection.
2. B. Use the diagnostic to prioritize previously missed discrete
   corrections in the highest potential orientations. Seeds 1901 to
   1904, four single-threaded workers of up to 420 s each.
3. C. Change the frame filter to admit new angles and examine their
   compatibility with the coupled integer problem. Deterministic
   bank scan up to 240 CPU s, two pilots 1911 and 1912 up to 420 s
   each. Record the number outside the original list.
4. D. An independent diagnosis of which contacts are expensive under
   grid rounding can identify a better screening rule. No candidate
   generation. Up to 60 CPU seconds.

Elapsed limits are search only. Verification and builds are separate.
A negative result applies only to these heuristic searches. Record
failed approaches. Compare against the latest board at the end.
