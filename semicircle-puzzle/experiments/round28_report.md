# Round 28 — Which smaller circles survive the contact test?

The [opening](leaderboard_r27_end.json) and [closing](leaderboard_r28_end.json)
snapshots place our [independent round 15 grid](../solutions/round15_official.json)
second of 50 at **2.948526931599013**, tied on score with third.
The leader scored 2.9485269238856113. The local public comparison
scored 2.948526950912552. The [clean verification](round15_validation.json)
reproduced the incumbent and its positive geometric overlap. Its SHA-256
is `3faebd23c6622d197451d67bc3d89936f50b5b1c1283bd00702fc69b5aed6399`.
All six pilots retained these bytes. There was no new submission.
The strict bounds remain 2.834 < R* ≤ 2.948680783872.

| Arm | CPU seconds | Summed wall seconds | Result |
| --- | ---: | ---: | --- |
| A, calibration | 19.68 | 19.67 | Six successful recoveries of the accepted file |
| A, negative control | 33.75 | 34.27 | Width-three exclusion by two independent searches |
| B/C, compatibility diagnostic | 47.70 | 49.87 | 17 unsuccessful one-step repairs |
| B, original reference | 881.07 | 892.01 | 201,597 frames, 473,149,522 nodes, 112 leaves |
| C, displaced reference | 440.17 | 446.01 | 59,483 frames, 408,844,490 nodes, 320 leaves |

## Recovery and coverage

The [calibration](runs/r28a_calibrate/result.json) used the early
round 9 B reference and index 36445 of the combined orientation bank.
The 31 free integers came from enumeration. The incumbent file was
used for comparison only. Both the original and displaced reference
recovered the accepted grid at a threshold of the accepted score plus
10⁻⁹ and residual radii 0.064, 0.077 and 0.09. At the leading score
we also tested the first 384 assignments. The supplemental
[compatibility test](runs/r28a_patch/result.json) selected the smallest
maximum local overlap per reference, frame and tilt at radius 0.09
among the below-target circles. None of the 17 selected examples had
a one-step repair in the patch model. The positive control passed.

Arm B used four disjoint shards of the 415,478-row combined bank.
Arm C revisited 25,747 rows of that bank and 33,736 of the separate
round 24 bank. The latter produced no leaves. Across both arms there
were 261,080 frame visits including repeats and 783,240 tilt trials.
The time budgets limited coverage. No trial reached its individual
node or output cap. Radius, reference and sampling order differed,
so the aggregate counts do not isolate the effect of displacement.

## Failure localization

Among the 432 leaves, 328 had measured radius below the leading
threshold, including repeats. All 432 failed local contact area checks.
For each pilot with below-target leaves, the file minimizing the
maximum measured contact area was serialized and checked with the
pinned scorer. Each failed. The table lists measured containment
radii of **invalid** grids. Body labels are zero-based.

| Run | Frame | Radius | Largest area divided by tolerance | Official overlap pairs |
| --- | ---: | ---: | ---: | --- |
| [2801](runs/r28b_s2801/result.json) | 18867 | 2.9485269197671067 | 1.007103 | 3–13, 7–13, 10–13 |
| [2802](runs/r28b_s2802/result.json) | 24766 | 2.948526909507546 | 1.008559 | 3–13, 7–13, 10–13 |
| [2803](runs/r28b_s2803/result.json) | 943 | 2.948526922313354 | 1.013858 | 0–3, 7–12, 13–14 |
| [2811](runs/r28c_s2811/result.json) | 20462 | 2.948526921547111 | 1.001684 | 3–13, 3–14, 7–13, 12–13 |

The supplemental [negative control](runs/r28a_negative/result.json)
uses frame 20462. We reapplied the [round 25 argument](runs/r25a_box/README.md)
to its printed poses. Both integer searches closed 85,337 nodes with
the same input digest. In the exact polygon model with true half-disk
containment, no simultaneous changes of up to three steps in each
of the 45 printed variables attain the leading threshold. This
conclusion does not cover floating-point errors or larger moves.

Every selected rejection has a conflict incident to body 13. This
selection does not establish a universal obstruction. A future
comparison should hold the same frames and radii fixed while adding
a joint local feasibility test for the neighbors of body 13 before
enumerating the remaining bodies. A valid test must preserve the
positive control. Measure the surviving assignments per CPU second
and verify any smaller circle with the pinned judge.

See the [declaration](round28.md), [reproduction commands](r28/README.md)
and [ledger](results.tsv). Two consecutive rounds without a valid
improvement close this stage.
