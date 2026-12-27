# Round 43 — Which changes can produce a new graph?

**Second of 52, tied with third.** Both the [opening](leaderboard_r43_start.json)
and [closing](leaderboard_r43_end.json) standings record the leader at
2.9485269238856113 and our [round 40 file](../solutions/round40_official.json)
at **2.9485269315990124**. The difference is 7.7134 × 10⁻⁹. The closing
check was at 17:18:55 UTC on 27 December 2026. No improved candidate
qualified for submission. The [round 40 receipt](submissions/submission_20261227T163721Z_adf79c98faff.json)
remains the latest one.

All seven retained files matched SHA-256
`adf79c98faff753ea4619ca67092d3afcc739a2d840040f868ebc24258119fc1`.
The [pinned CLI](runs/r43d_suffix/validation.json) accepted this file.
The [independent audit](runs/r43d_suffix/audit.json) found positive-area
overlap. The largest pinned pair area was 9.999051542607028 × 10⁻⁷.
Our initial poses came from the two independent round 35 branches.
R. McMeekin's [published witness](../solutions/SOURCES.md) at
2.948526950912552 served only for comparison. The strict bounds remain
2.834 < R* ≤ 2.948680774624.

| Arm | Observation | Best retained radius | Measured CPU seconds |
| --- | --- | ---: | ---: |
| A | Both choices of contact priority failed on 79,872 matched tasks | 2.9485269315990124 | 531.76 |
| B | A single partial reflection produced no third graph on three strict witnesses | Proof only | 42.05 |
| C | The new linear region recovered every in-range historical key | Diagnostic | 107.07 |
| D | 39,751 new core assignments tested, no complete vector | 2.9485269315990124 | 671.32 |

The [24 runs](results.tsv) used 1,352.20 measured CPU seconds.
Two failed filters left no timings. Charging both their full allowances
of 46 seconds gives 1,444.20 CPU seconds for budget accounting. Each
arm shared its [declared budget](round43.md). The six five-minute
pilots took 260.78 to 297.96 wall seconds each. Verification, compiler
subprocesses and reporting are separate.

## A. Do the two conflicting contacts predict a better direction?

We shifted the center of the residual ball by 0.021 in a zero-sum
direction on the 30 free weighted slacks. Seed 4301 targeted (9,14).
Seed 4302 targeted (4,10) and (12,14), the conditional conflict from
[round 42](round42_report.md). Both used the alternate branch, the
incumbent score minus 6 × 10⁻¹⁰, radius 0.077, spread 425 and trust
limit 1,510. The variable pair screening allowance was 0.0115, with
0.00035 on the six core pairs. The judge stayed fixed.

| Pilot | Tasks | Nodes | Complete vectors | Individual caps |
| ---: | ---: | ---: | ---: | ---: |
| 4301 | 79,872 | 239,777,517 | 0 | 0 |
| 4302 | 86,208 | 226,805,968 | 0 | 0 |

The first 79,872 identifiers were identical in order. Both settings
[recovered the alternate control](runs/r43a_controls/result.json) at
its score plus 10⁻⁹ and the saved rejection with allowance 0.018.
Control matching ignores up to three steps of angle 8.

The [ablation](runs/r43a_ablation/result.json) repeated the first 768
tasks and seven earlier rejection tasks under both shifts. At the
original settings the two searches used 3,571,720 and 3,148,390
nodes. Raising the screening allowance to 0.018 on either group alone
gave zero vectors. Raising it on all three contacts gave 15. Raising
it on all variable contacts gave 66 with the same counts by priority
as the earlier failures. Both shifts gave identical counts for each
mask. This diagnoses where the screen cuts the tree. These counts
provide no evidence of improved geometric feasibility.

## B. Which subsets can move by reflection?

Join two bodies if reflecting just one about a chosen radial line
creates a forbidden overlap. Reflecting either endpoint gives the
same overlap by symmetry. Every possible reflected subset must be a
union of components. The [integer verifier](r43b/README.md) checks
a forest of these edges on closed intervals covering every line.

* For the round 12 continuous construction and both strict round 36
  witnesses, 370 intervals and 5,168 edges leave only {3} and {3,6,8}
  up to complement among proper nonempty choices. At distance threshold
  0.0001 every feasible result has one of the two known near-neighbor
  graphs. The recovery of the known switch has certified clearance at
  least 4.999589 × 10⁻⁹.
* For both round 35 references, the round 40 grid and the round 41
  rejection, 414 intervals and 5,774 common disks limit the same
  operation in the ideal polygon model. The smaller side can only
  be {1} or {1,8,9}, with {1,6,8} replacing the triple on 35 A.
  This holds even after independent changes with center displacement
  plus absolute angle change at most 0.025 per body. The stored
  enclosure center of each file fixes the origin.

The second statement restricts subsets. The final graph can change
under perturbation. Neither result covers two different axes in
sequence or arbitrary starting packings.

## C. What was missing from the integer search?

At the leader's radius, six fixed contact rows and five wall rows
define eleven linear slacks in eleven variables. A positive weighted
sum cap of 0.165 and a contact reserve of 0.0015 give a simplex.
We projected out translation and bounded its rotation over bins
of up to 5,000 microradians. The [derivation](../paper/r43.tex)
explains how the projected hull replaces an offset limit. We scanned
all 6,283,185 signed reference angles in 1,257 bins per graph.

| Branch | Raw keys | Within cap | Old keys within cap | Missed old keys | New keys | New beyond two steps |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| [Alternate](runs/r43d_filter0/result.json) | 308,312 | 152,372 | 132,911 | 0 | 19,461 | 14,908 |
| [Established](runs/r43d_filter1/result.json) | 327,223 | 160,904 | 140,614 | 0 | 20,290 | 15,537 |

We compared all ten physical integers against the respective
180,000-row banks. A key records the reference angle, four relative
centers and angle 9. Counts are per branch and may share coordinates
across branches. The first new keys by cost ranked 12 and 9. The
first outside two steps ranked 284 and 300. The largest observed
offset within the cap among new keys was seven.

The original filters mistakenly included two annotation columns in
the offset calculation. Both failed. We retained the
[original source difference](r43/initial.patch), fixed the slice,
limited batch sizes and repeated both filters in D on the original
projected arrays. A regression test compares annotated and bare keys.

The [nine controls](runs/r43c_contacts/result.json) all occurred in
the projection. Across their 54 core contacts the median absolute
slack error was 0.000178 grid units. The largest was 0.010537,
where the model predicted 1.888378 against 1.877841 measured with
the full polygons. The reserve is heuristic. Matching earlier keys
checks the implementation on that sample and gives no completeness
guarantee for the nonlinear problem.

## D. Can we complete the new assignments?

For each new key we ranked six tilt choices by the round 41 phase
model. The narrow search used radius 0.068, target L + 6 × 10⁻¹⁰
for leader L, and variable pad 0.004. The wider one used radius
0.079, incumbent minus 10⁻¹⁰ and pad 0.009. Both used the new core
reserve. The [coverage replay](r43/coverage43.py) checks key uniqueness,
the full narrow permutation and membership of every wide task.

| Branch | Narrow | Wide | Narrow tasks left |
| --- | ---: | ---: | ---: |
| Alternate | 116,766 | 36,576 | 0 |
| Established | 117,120 + 4,620 | 30,096 | 0 |

The [suffix](runs/r43d_suffix/result.json) started with a fresh
basis. These 305,178 visits used 319,682,613 nodes with no individual
task caps and no complete vector. Only the narrow settings covered
all scheduled tilts. The experiment leaves larger balls and other
tilts open.

## Decision

Keep the accepted file. The clean replay passed 219 project and
upstream tests, Ruff, candidate checks and both reflection verifiers.
See the [replay guide](r43/README.md) and [paper](../paper/main.pdf).
Next, assign each body one of four actions for two radial axes,
using identity, either reflection, or their ordered product. Check
pair compatibility only in the final configuration. This permits
temporary conflicts after the first reflection. Compare the number
of noncongruent feasible graphs against the one-axis controls before
investing in integer completion.
