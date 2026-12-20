# Round 16 — A conditional exclusion for all simultaneous one-step moves

The [standings](leaderboard_r16_end.json) at 13:03 UTC on December 20,
2026 showed our [round 15 solution](../solutions/round15_official.json)
second of 50 at **2.948526931599013**, tied in score with third.
First place was 2.9485269238856113. The six new searches retained the
same SHA-256 and no duplicate submission was made. The public control
at 2.948526950912552 remains a comparator only. The retained solution
has genuine overlap. See the [round 15 report](round15_report.md),
[protocol](round16.md) and [ledger](results.tsv).

| Check | CPU s | Sum of wall s | Outcome |
| --- | ---: | ---: | --- |
| A, finite neighborhood | 73.67 | 82.08 | No witness at the stated threshold |
| B, restored wider search | 1139.56 | 1257.10 | Retained the accepted radius |

## Local statement

Start at the 15 serialized poses. Allow each of the 45 scalar entries
to change independently by −1, 0 or +1 microstep in its own units.
Conditional on the recorded polygon pair decisions, **none of these
3⁴⁵ assignments packs at true enclosing radius 2.94852693159900 or
less**. This excludes a leaderboard-scale gain in this neighborhood
under the geometric containment model. The proof leaves a small
interval below the true radius of the current file. It does not bound
roundoff in the scoring routine or larger movements.

1. Compute the official polygon compatibility mask on each of the 30
   contacts for all 27 by 27 combinations of poses. Ignoring the other
   pairs can only enlarge the feasible set. The smallest distance from
   the numerical area cutoff was 1.78512 × 10⁻¹¹.
2. Use 11 integer normals n of length at most M = 10¹⁵. For each
   available pose compute a lower bound on the projection of a point
   of that half disk. On an arc, the radial direction is certified
   inside and its unit-radius contribution is bounded below by
   nᵀn/M. For the endpoints of body 1, enclose the signed dot product
   using the Taylor bounds of round 12. The support inequalities
   use integer microunits and round the left side down.
3. The enclosing center cancels from every positive combination of
   wall inequalities with balanced normals. The 55 triples yield
   necessary cuts. For each term, the minima of the other two terms
   bound its largest allowable value, even if both terms refer to the
   same piece. Propagate this rule and the pair masks until stable.
4. Branch over every remaining option of a body with the smallest
   nonsingleton domain. The [full tree](runs/r16a_box/result.json)
   closed in 38 nodes, with 28 pair contradictions and 7 wall
   contradictions. At the looser radius 2.948526931600 the test
   retains a witness.

The [proof data](runs/r16a_box/proof.json) separate integer arithmetic
from the floating-point polygon decisions. Rebuilding the 21,870
intersections in a clean environment reproduced the same masks.
The [support certificate](r15_support.py) independently identifies
bodies 2, 5 and 11 as the supports of the true circle at the initial
file. Any genuine improvement within the verified angular margin must
move their relative centers. A subsequent search should branch on
multi-step changes to those relative centers before solving the
remaining pieces.

## Wider search

We restored the independent round 9 B contact set at coefficients
(245,65) microunits and used a wider integer error ball on 30,927
frames from the profiled list. Ninety-four frames reached the node
cap. All ten projected improvements failed the nonlinear area test.
The wider search was heuristic and does not extend the exclusion.

## Reproduce

Run from the puzzle directory. The first three commands use only
the project environment. The last two need the optional [integer
search dependency](r14b/README.md).

```bash
python3 experiments/r15_support.py
.venv/bin/python experiments/r16_verify.py --rebuild-pairs
.venv/bin/pytest -q tests/test_r16.py
export PYTHONPATH=.cache/r14-geometry:experiments:experiments/r14b:experiments/r15
.venv/bin/python experiments/r16_search.py 1601 --run-id repeat_1601
```
