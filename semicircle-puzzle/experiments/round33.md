# Round 33 — Joint diameter motion and the cost of a fixed exterior

The [opening scores](leaderboard_r33_start.json) give the leading radius
2.9485269238856113 and our accepted 2.948526931599013. Use the signed
six-decimal independent file and four distinct failures from round 30.
Do not use public poses.

* A. Release body 0 with 3,7,13,14. Can the files now be repaired?
  Test the incumbent control and the four rejections by exact polygon
  necessary conditions with wall constraints. Prioritize seed 3003.
  Try widths through 32. Deterministic, one process, 390 CPU seconds.
* B. Search for the smallest additional set of moving bodies that
  could remove every conflict in the local linearized model. Use
  discrete relative tilt cuts on both flat pairs, compare continuous
  and integer motion, check the actual polygons for any predicted
  solution. Deterministic, up to 150 CPU seconds.
* C. Can a support change elsewhere permit an extension? Use the
  coupled flat pairs and let the full set of centers move relative
  to body 1. Focus on angular offsets and slow directions not covered
  by the earlier pilots. Four single-threaded pilots, seeds 3301 to
  3304, each with 150 wall seconds. Up to 80 CPU seconds for controls.
  Record settings before the search.

Keep the same score and submission contract. No automatic promotion
of a predicted radius. Retain every failure and report each arm.

### Arm C settings

Use orientation values in integer-rank order from round 30. Ignore all
stored choices of the relative centers and try both signs of one tilt
step as well as zero. The first two pilots compare full and reduced pose
regularization on the restored (450,110) geometry. The next two test
displaced references (140,−70) and (790,−120) with reduced regularization.
Widths of the residual balls are 0.106 and 0.115. Use the full 55
balanced wall triples and two secant costs. Test the accepted assignment
at its own angle. Use separate single-thread processes. Log node caps.
