# Round 35 — A second contact graph reaches the same continuous scale

[Opening](leaderboard_r35_start.json) and [closing](leaderboard_r35_end.json)
scores place the independent [round 15 file](../solutions/round15_official.json)
second of 50 at **2.948526931599013**, tied with third. The leader had
2.9485269238856113. Our file passes the pinned judge with geometric
overlap. The attributed [public control](../solutions/SOURCES.md) scored
2.948526950912552. No public poses entered this [round](round35.md).

| Experiment | CPU s | Summed wall s | Result |
| --- | ---: | ---: | --- |
| A, fixed contacts | 5.64 | 5.69 | Continuous radii 2.9485312064145623 and 2.948526549759249 |
| B, random rearrangement | 428.99 | 429.32 | Pinned best 2.9619490365268555, overlapping |
| C, polygon inequalities | 79.37 | 79.36 | Best continuous radius 2.9485265497327133 |

[Arm A](runs/r35a_compare/result.json) put the double endpoint support
at index 1 in each branch, fixed its angle and kept the enclosure
center constant. Round 8 A comes from the independent seed 44 archive.
Round 9 B supplied the later grid searches. Both have 30 pair contacts
and 11 wall constraints, but backtracking found no adjacency isomorphism
at signed clearance below 0.0001. The final radius slope norm on A
was 0.00337, versus 3.26e-9 on B. A stalled step provides no optimality
evidence.

[Arm B](r35b/README.md) generated 12,434 trials and saved 337
unrounded checkpoints. Five rounds of vertex coloring identified at
least 173 distinct threshold graphs with wall labels. The best two
rounded controls passed local validation and had true overlap. The
randomized search did not reach a competitive radius.

[Arm C](runs/r35c_inequalities/result.json) allowed slack in the
contacts and free changes of the active set. We used SLSQP in boxes
of half-width 0.004, with increments in length or radians. Each patch
included every pair with clearance below 0.018. The retained iterate
had to pass the unrounded polygon area check. We recomputed all pair
areas and the enclosing circle after each fit. The solver termination
status and the best retained iterate describe different quantities.
Three of four round 4 starts ended on the reference threshold graph.
The six B inputs were chosen from the files available during the B run.
A [fresh box](runs/r35c_recenter/result.json) also tested B's final
best checkpoint, yielding 2.961719336900013. Seed 44 improved from
2.9485270935677543 to 2.9485265497327133 after recentering. Its
difference from round 9 B is only 2.65e-11. We do not infer a
strict ordering or a valid printed solution from these continuous fits.

The [next experiment](round36.md) compares the geometry across
branches and tests printed coordinates. No new submission.
See [commands](r36/README.md) and [ledger](results.tsv).
