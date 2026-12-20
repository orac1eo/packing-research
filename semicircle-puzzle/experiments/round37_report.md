# Round 37 — Same printed core, two completions

The [opening](leaderboard_r37_start.json) and [closing](leaderboard_r37_end.json)
snapshots agree. The independent [round 15 grid](../solutions/round15_official.json)
is second of 50 at **2.948526931599013**, tied with third. It passes
the pinned judge with geometric overlap. The leader scored
2.9485269238856113, and the attributed [public control](../solutions/SOURCES.md)
scored 2.948526950912552. No public coordinates entered the search.
[Online validation](runs/r36b_replay/server_validation.json) rejected
the earlier round 36 near miss on the same three pairs as the local judge.
No new submission.

| Arm | CPU s | Summed wall s | Observation |
| --- | ---: | ---: | --- |
| A, alignment and diagnostics | 11.57 | 11.86 | Six recoveries of known solutions |
| B, paired search | 1213.44 | 1252.43 | 64,764 cores, 117 complete leaves, no area passes |
| C, bounded repairs | 220.12 | 226.94 | At least 12 bodies must move within the seven-step box |

## A. Matched cores

A stored offset has meaning only relative to the rounded center that
generated it. We reconstructed the signed angle of body 1, the eight
integer center coordinates of bodies 2, 8, 11 and 9 relative to body 1,
and the angle of 9. The 200,000 round 36 and 415,478 round 23 entries
share [198,231 exact keys](runs/r37a_pair/result.json). Roll each key
back into both charts, evaluate the six fixed contact prices and five
wall prices, and add the cheapest relative tilt penalty on 0–3.
Sorting the 417,247 distinct keys by the lower of the two costs puts
the incumbent at zero-based index 41,233. The best alternate control
is at 2,044. At three different residual radii [both recoveries](runs/r37a_control/result.json)
matched the printed grids after removing a common integer translation.

The first directional diagnostic applied the shift of the origin
to the wall rows with the wrong sign. The [corrected run](runs/r37a_corrected/result.json)
restores the proper sign. The error did not affect the pair rows or
the search. Among six displacements per chart, the largest helpful
pair correction was about 0.0184 millionths of length, compared with
the uniform allowance of 0.002 on most contacts. This motivated
[round 38](round38.md).

## B. Completion at the leading threshold

Each of six workers searched the same two graphs on its own disjoint
part of each block. A naming collision with an earlier pilot interrupted
imports before the first run. Renaming the driver to pilot37.py
resolved it. Search timings exclude startup and verification.

| Graph | Nodes | Leaves | Below leader | Passed pair tests |
| --- | ---: | ---: | ---: | ---: |
| Seed 44, alternate | 313,998,348 | 67 | 0 | 0 |
| Round 9 B, established | 357,187,535 | 50 | 16 | 0 |

The 16 leaves can include repeats. The saved below-target failures
from [3701](runs/r37b_s3701/search.json), [3703](runs/r37b_s3703/search.json)
and [3705](runs/r37b_s3705/search.json) also failed the pinned scorer.
No tree cap fired. Time, the local fit, the two tilts and a finite
search radius still limit coverage. Each pilot retained the accepted
file with SHA-256
`3faebd23c6622d197451d67bc3d89936f50b5b1c1283bd00702fc69b5aed6399`.

## C. The cost of repairing the alternate near miss

For the single rejected round 36 grid at frame 9353, changes within
three steps per variable cannot reach the leading threshold under
the exact polygon and half-disk wall model. If all variables instead
move by up to seven steps, any successful repair changes at least
12 distinct bodies. The 12-body search timed out. The result does
not imply that moving 12 bodies suffices or cover floating-point
scoring errors. See [proof and timed-out cases](r37c/README.md),
[plan](round37.md), [replay](r38/README.md) and [ledger](results.tsv).
