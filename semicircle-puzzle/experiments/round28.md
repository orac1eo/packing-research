# Round 28 — Return to profiled orientations with all triples

Use the [round 27 close](leaderboard_r27_end.json) as the opening
snapshot. Start from the original round 9 B geometry underlying
round 15 and the ranked round 23 and 24 pools. All comparisons use
the same independent round 15 incumbent and hash as in
[round 27](round27.md). Target the leading 2.9485269238856113.
All indices are zero-based. No public coordinates.

A. Complete triple propagation should retain the positive control
starting only from a ranked core assignment. Rebuild the incumbent
at index 36445 of the round 23 combined bank at a relaxed radius.
Compare the original and a displaced linearization with the new
31-dimensional search. Diagnose false exclusions on recovery failure.
Up to 150 CPU seconds of single-threaded calibration and controls.

B. Search the bank of 415,478 assignments with the original reference,
including the less explored ranks. Four deterministic shards 2801
through 2804 ordered by angular blocks to reuse the reduced basis.
Compare actual overlap and containment after enumeration. Allow 225
wall seconds per single-threaded pilot.

C. The same wall constraints at a displaced reference may favor
other angular phases and different soft-mode displacements. Use
two single-threaded pilots 2811 and 2812, 225 wall seconds each,
on the combined and alternate banks respectively. Prefer high
potential frames and wider residual radii where throughput allows.
A calibration CPU cap of 60 seconds is shared by B and C.

Only the frozen judge may promote a file. Audit retained files and
report failures, timeouts and retained scores. Stop at the plateau
gate after this round if there is no improvement.
