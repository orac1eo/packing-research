# Round 32 — Independent angular phases on the square lattice

Use the [round 31 close](leaderboard_r31_end.json) as opening snapshot.
Start with the independent round 15 submission and distinct below-target
grids saved in rounds 24 (the three representatives), 28 and 30.
The incumbent score is 2.948526931599013, the leader 2.9485269238856113.

* A. Quarter turns preserve integer centers but alter the phases of
  the signed angle coordinates. Test simultaneous changes of at most
  one step on every coordinate after each of four turns. Use local
  polygon patches and rational wall projections. Compare with the
  identity and retain the incumbent at a relaxed radius as a control.
  Deterministic, 120 CPU seconds, one thread.
* B. Search the wider neighborhood of the nearest signed-grid rotations
  about each of the four turns. Release 40 independent integers with
  one pose fixed and two relative tilts enumerated or repaired. Compare
  four schedules 3201 through 3204, one per turn. Center the angular
  windows on the printed pose of body 1. Include the fractional residual
  of every principal angle after rotation. Test both diameter constraints.
  Four single-thread pilots, 135 wall seconds apiece. Allow 90 CPU
  seconds for controls. Score improvements on the original file format.

Do not claim a strict construction from an area pass. Preserve rejected
predictions and limits. Close the stage after two rounds without gain.
