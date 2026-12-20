# Round 24 — New assignments and failed geometric repairs

The [opening](leaderboard_r24_start.json) and [closing](leaderboard_r24_end.json)
snapshots place the independent [round 15 grid](../solutions/round15_official.json)
second of 50 at **2.948526931599013**, tied on score with third. The
leader is at 2.9485269238856113. The local public control is at
2.948526950912552. The [clean verification](round15_validation.json)
reproduces the incumbent's pinned score and geometric overlap.
All six pilots retained SHA-256
`3faebd23c6622d197451d67bc3d89936f50b5b1c1283bd00702fc69b5aed6399`.
There was no improving valid submission. Strict bounds remain unchanged.

| Test | CPU seconds | Summed wall seconds | Observations |
| --- | ---: | ---: | --- |
| A, four choices per angle | 102.65 | 18.71 | 6,283,185 angles, 519,403 retained tuples, 120,469 outside the previous union |
| B, new combinations | 709.55 | 718.51 | 68,219 visits, 289,085,748 nodes, 242 leaves, six area passes |
| C, complementary ranks | 710.40 | 718.52 | 77,417 visits, 222,269,232 nodes, 533 leaves, three area passes |
| D, control and diagnostic replays | 78.15 | 79.85 | 1,047 leaves, 67 area passes, no gain |

The [new bank](runs/r24a_bank/result.json) includes 86,868 distinct
angles absent from the union of rounds 15, 18 and 19. This is a
comparison with that stored union only. The high-ranked subset contains
657 new tuples with updated cost below 0.15. B and C deliberately
use different frames and fits. C starts at sorted block 11 of the
round 23 bank. The first ten blocks contain 80,000 rows. Coverage
is time limited and can overlap the end of round 23. Neither pilot
group reached a per-branch node or leaf limit. All nine area passes
fell outside the desired radius. No angular repair helped. Best and
median scores are the same in each group.

## How much does the quadratic screen miss?

The [control](runs/r24d_control/result.json) uses the winning frame
and the first 384 frames of the round 15 pool. The original quadratic
and wall filters passed 12 leaves. Direct polygon patches passed
those 12 and 55 others on contact area alone. All 55 outside the
winning frame required larger enclosing radii. The smallest such
radius was approximately 2.94852703735. Relaxing the quadratic test
changed the number of area passes without improving the objective.
At the accepted placement, changing angle 8 alone by −2, −1, 0 or
1 microradians passed both incident contact tests in the ±8 scan.

## Which changes would a smaller circle require?

[Rechecking containment](runs/r24d_frontier/result.json) identified
18 leaves below the leading radius in three frames. Each file was
serialized and checked with the [pinned judge](runs/r24d_rejections/result.json).
**All 18 were invalid.** Every file has at least four overlap errors.
The following radii describe enclosing geometry only.

| Bank index | Approximate radius | Overlap errors common to all six files in that frame |
| ---: | ---: | --- |
| 172 | 2.948526913375 | (0,7), (7,12), (12,13), (13,14) |
| 229 | 2.948526893655 | (4,5), (7,13), (10,13), (12,13) |
| 345 | 2.948526922896 | (0,3), (0,6), (3,13), (7,13) |

At index 172 the largest measured contact area is about
1.002891156 × 10⁻⁶, 0.2891% over the limit. A [simultaneous repair
test](runs/r24d_repair/result.json) considered −1, 0 or 1 per coordinate
of every body. It used padded contact patches, an area allowance of
10⁻¹⁴ above the threshold for pruning and the round 16 wall cuts.
The 18 numerical searches closed after 336 nodes with no witness.
The result is conditional on those computed masks. It gives no
exclusion outside the tested neighborhoods.

The recurring contacts at body 13 suggest fixing the three supporting
centers in each promising frame and jointly changing the poses of
7, 10, 12, 13 and 14. At 172 the (0,7) contact and at 229 the (4,5)
contact must also be repaired. The six files in each frame are
correlated. The three frames do not establish a general bottleneck.

Both P0 rounds retained the same best valid radius, reaching the
stopping rule. See [the declaration](round24.md), [reproduction
commands](r24/README.md) and [ledger](results.tsv).
