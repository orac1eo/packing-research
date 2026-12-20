# Round 39 — How many center choices can complete at a fixed orientation?

**The best score remains 2.948526931599013.** Our independent
[round 15 grid](../solutions/round15_official.json) was second of 50
at [opening](leaderboard_r39_start.json) and [closing](leaderboard_r39_end.json).
Third had the same score. The leader scored 2.9485269238856113.
The public control by R. McMeekin scored 2.948526950912552 locally.
We used no public starting poses. All eight competitive pilots retained
the incumbent, SHA-256
`3faebd23c6622d197451d67bc3d89936f50b5b1c1283bd00702fc69b5aed6399`.
The pinned validator accepts it and the independent audit detects
positive-area intersections. No improvement qualified for submission.
The strict bounds remain 2.834 < R* ≤ 2.948680774624.

## What changed

We tested whether keeping one core per orientation misses a viable
packing. We used the two round 35 models and selected orientations from
the round 37 bank. The [joint search](r39/release39.py) takes only the
signed angle from the bank. It places body 1 at the relative origin.
The remaining fourteen centers move independently on the integer grid.
Fixing two relative angles per tree leaves twelve angular variables.
The new nine-dimensional block spans four relative centers and one
angle. We first project its columns off the 31 old columns to measure
the least cost of a real completion. We then use a common integer
search budget for both blocks. See the [derivation](../paper/r39.tex).

| Arm | CPU s | Sum of worker wall s | Observation |
| --- | ---: | ---: | --- |
| A, recovery | 1.81 | 3.15 | Both printed grids recovered up to common translation |
| B, joint search | 1,320.78 | 1,428.10 | 568,000,415 nodes, zero leaves |
| C, independent enumeration | 233.83 | 242.74 | 23,424 alternative assignments tried at the competitive threshold |
| D, wider search and diagnostics | 276.87 | 334.70 | 139,294,814 competitive nodes, zero leaves |

The [ledger](results.tsv) totals 1,833.28 CPU seconds over 14 runs.
Worker times overlap. These figures exclude separate verification,
including a 25.27 CPU second witness replay. The
[predeclared budgets](round39.md) apply per arm.

**A.** All six combinations of branch and fit parameters recovered the
[known relative centers](runs/r39a_recovery/result.json). The established
branch needed one additional microradian on body 8. A
[seven-angle check](runs/r39a_recheck/result.json) recovered both
complete poses. The test supplies the orientation and the local
continuous model, so it checks decoding and search coverage locally.

**B.** At 2.9485269241856114, the six workers visited 117,770
orientation and branch combinations over 60,854 distinct orientations.
They visited 1,775,688 center patterns summed over those combinations,
of which 1,657,932 differed from the first row at the corresponding
angle. Across 117,764 visits at least two patterns entered the shell
search. None produced a complete vector. No tree reached its limit.

**C.** An [independent selector](r39c/README.md) found multiple
positions for 31,806 of 115,322 input orientations. It produced
39,018 alternative assignments outside the stored 120,000 rows.
At 2.948526931499013, the cheaper branch for each of 23,424
alternatives yielded zero leaves over 12,272,603 nodes, with no caps.

**D.** We chose orientations from C's alternatives and used three
tilts instead of two. At C's competitive target the two wider pilots
tested 4,779 orientation and branch combinations and 69,942
center patterns, with no caps. B and D together visited 61,751
distinct orientations. C used a different traversal.

## What happens when the target tightens?

| Orientation in radians | Relative component changed in core | Best checked score | Other checked score |
| ---: | --- | ---: | ---: |
| [3.036766](runs/r39c_complete/result.json) | x of body 2, −2.442650 to −2.442651 | 2.9485270551936367 | 2.948527093864488 |
| [2.936721](runs/r39d_witness/result.json) | y of body 8, 1.665000 to 1.664999 | 2.9485270968616413 | 2.9485270997864403 |

The two comparisons used targets 2.94852712 and 2.94852716.
Only one relative center component changed **within the core** in
each example. The shell was free to change. The second comparison
hit the 512-leaf cap in each tilt and yielded 924 polygon patch passes
among 1,024 leaves. All six retained control files across C and D
passed CLI validation and failed strict nonoverlap.

We [replayed four angles](runs/r39d_trace/result.json) with B's
settings at eight targets. At the incumbent orientation 2.137960,
the search still reached eleven center patterns at both competitive
targets. At 2.948526931499013 one pattern yielded twelve full vectors.
All twelve had independent enclosing radius 2.9485269315991305,
above the target. At 2.9485269241856114 no vector survived. Across
the four angles at this tighter target the counts of patterns were
31, 29, 19 and 11, all with zero leaves. These results locate the
observed loss during completion. They do not exclude other integer
solutions or quantify false negatives from the fitted inequalities.

## Next test

Record the first failed pair or wall inequality along the nearest
discarded completions. Compare the predicted slack with direct
polygon checks after restoring those coordinates. Use the resulting
error to decide whether to relax a fitted cut or change the active
contacts. Recheck positive controls at matched budgets.

[Reproduction and archive checks](r39/README.md) include the
coverage calculation. The locked environment passed all 195 project
and upstream tests, Ruff and the final verification script.
