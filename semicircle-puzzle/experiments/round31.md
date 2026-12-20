# Round 31 — Pricing area tolerance and testing minimum covers

The [opening leaderboard](leaderboard_r31_start.json) gives a target
of 2.9485269238856113 and our accepted score 2.948526931599013.
Use the independent round 15 submission, the four distinct rejected
files from round 30 and the round 9 B reference. Do not change the
scoring rule or rely on noncanonical encodings.

1. A. Does the public per-pair polygon area tolerance leave asymmetric
   slack that a single uniform clearance model misses? Measure all 105
   pairs, the 30 modeled contacts, strict separation and enclosing
   support on the independent incumbent and four rejections. Check
   the scorer against the leading radius gap. Deterministic, one
   process, 90 CPU seconds including exploratory diagnostics.
2. B. Can the two minimum common covers {3,7,13}, {7,13,14} or their
   union repair the four distinct saved rejections with the exterior
   fixed? Use integer poses and retain the incumbent as a positive
   control. Deterministic, one process, at most 420 CPU seconds.
3. C. Test the sensitivity of integer search to the distribution of
   allowable pair areas and to the radius cutoff. Compare distinct
   settings on the combined core bank in the round 30 integer order.
   Predeclare the settings before starting pilots. Up to 120 CPU
   seconds of preparation and controls and four single-threaded
   180-wall-second pilots, identifiers 3101 through 3104.

Save the most promising rejections separately. Compare only valid
scores. Recheck any improvement with the pinned CLI, independent
geometry and server validation before submission.

### C settings

The existing internal cap is 0.999997 times the official tolerance.
Use it in 3101 and the full rule in 3102–3104. Use a common
(450,110) reference, 0.078 residual radius and both discrete tilts
in the matched pair 3101/3102. Search up to the retained score
minus 10⁻¹², and count below-leader cases separately. In 3103/3104
use the leader as cutoff and the 30 contact constraints with variable
weights. Downweight each pair by the square root of its relative
typical area slack, clipped, and normalize the active product.
Use the accepted grid as a template. Test (450,110) and (0,0),
radius 0.082 and two tilts. Compare prefixes of 2,000. Fit the
full area correction at each reference from the local gradient.
Count every node. Save exact grids for any new incumbent.
