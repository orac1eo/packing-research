# Round 26 — Which motions can still improve the score?

[Opening](leaderboard_r25_end.json) and [closing](leaderboard_r26_end.json)
show the independent [round 15 solution](../solutions/round15_official.json)
second of 50, level on score with third. The first score is
2.9485269238856113. Ours is **2.948526931599013**, a gap of
7.7134 × 10⁻⁹. The [clean audit](round15_validation.json) reproduces
the score and positive geometric overlap. The public comparison is
2.948526950912552. All three pilots retained the accepted bytes with
SHA-256 `3faebd23c6622d197451d67bc3d89936f50b5b1c1283bd00702fc69b5aed6399`.
No new submission. The strict geometric bounds remain
2.834 < R* ≤ 2.948680783872.

## Necessary motion in the exact polygon model

Let each center move by an integer vector dᵢ in millionths and each
orientation by hᵢ in microradians. In any of the four frames below,
a packing at or below the leading radius must satisfy at least one of

* some component of dᵢ − d₁ has magnitude at least five,
* some |hᵢ| with i other than 8 is at least five,
* |h₈| is at least eight.

The statement assumes a common body labeling, exact 4096-vertex
polygons with intersection area at most 10⁻⁶ and true half-disk
containment. Translate every center back by d₁. This leaves all
tests unchanged and puts a counterexample into the searched box.
The four boxes have the same conclusion under arbitrary common
translations. This extends [round 25](round25_report.md) in relative
coordinates. An absolute box of width four allows relative steps of
eight. It remains unresolved. The proof gives no floating-point
roundoff bound, global optimum or stronger strict lower bound.

| Starting frame | Rows | Primary nodes | Independent replay |
| --- | ---: | ---: | ---: |
| Accepted round 15 | 194 | 80,447 | 80,447 |
| 172 | 198 | 36,097 | 36,097 |
| 229 | 196 | 99,843 | 99,843 |
| 345 | 199 | 29,047 | 29,047 |

[Replay](runs/r26b_replay/result.json) recomputed rational overlap
checks and matched the SHA-256 of every integer system. The positive
control at 2.948526931600 admitted zero displacement and a relaxation
witness. The [projection rule and commands](r26/README.md) explain
the rounding allowances. The first driver rejected four-body input
lines when converting back to absolute coordinates. The corrected
retry allowed four bodies. All absolute width-four and relative
width-seven tests timed out, as did the earlier relative width-five
and width-six tests. The first run completed only two relative
width-four exclusions within six seconds. The retry raised this
limit to 16 seconds and closed all four. The timing comparison
cannot isolate a speedup from the new inequalities.

## Moving the supports

With 14 relative centers free, the search retains 40 integer
coordinates after setting one pose and two relative tilts. The
[first control](runs/r26c_control/failure.txt) used the wrong matrix
dimension. The [corrected control](runs/r26c_check/result.json)
recovered the accepted grid and 12 area passes including repeats.
The pilots explored 54,818 orientation and tilt combinations.

| Seed | Frame | Nodes | Leaves after ten wall triples | Passed all wall triples |
| --- | ---: | ---: | ---: | ---: |
| 2601 | 172 | 20,695,353 | 281 | 0 |
| 2602 | 229 | 42,844,873 | 185 | 0 |
| 2603 | 345 | 14,368,710 | 44 | 0 |

We recomputed the actual enclosing circle and polygon contact
areas before the final wall screen on prefixes of
[3,677](runs/r26c_review_172/result.json),
[3,377](runs/r26c_review_229/result.json) and
[3,768](runs/r26c_review_345/result.json) visits. The CPU caps
stopped each prefix short of the planned 4,500 visits. Among
28 leaves, 19 passed all 30 contact patches. The smallest
computed radius among the 28 was 2.9485272856734617, too large.
No claim of official validity follows for these diagnostic points.
The remaining 482 leaves did not receive this direct check.

| Account | CPU seconds | Summed wall seconds |
| --- | ---: | ---: |
| A, width-seven proposals | 56.16 | 55.95 |
| B, calibration including timed probes | 91.48 | ≈93.57 |
| B, searches and independent replay | 406.18 | 408.81 |
| C, three pilots | 529.42 | 534.01 |
| C, prefix checks and controls | 92.29 | 96.60 |

The [ledger](results.tsv) includes a five-second charge for failed
setup and an estimated five wall seconds for the width diagnostic.
The sums include parallel jobs. Pilot timings exclude final validation.
The two-round plateau gate closes this stage.

A decisive next test would use the same frames, orientations and
residual balls, adding violated wall triples during enumeration.
Compare the number of full-wall leaves per CPU second against the
ten-triple filter. Measure the actual circle on every retained leaf.
Faster rejection alone cannot create a new packing in a fixed ball.
Use saved compute to try additional relative tilts or larger radii
in the fitting metric, with the competition target held fixed.
