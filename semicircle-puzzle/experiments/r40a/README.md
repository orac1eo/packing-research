# Where the accepted path fails

## Inverse replay

[trace40.py](trace40.py) captures the arguments of the archived round
39 kernel and runs the native enumeration unchanged. We recover each
known integer path by solving for its 40 reduced coordinates and
checking the decoded displacement exactly. Body 1 fixes translation
and orientation. The accepted path requires a final one-microradian
adjustment of body 8 after the enumeration, as in round 39. We evaluate
its actual contact areas after this adjustment.

Starting with the relaxed target equal to the respective printed score
plus 1e-9, we replay every resulting path at four targets. The reverse
traversal tests the remaining distance, individual inequality bounds,
the joint linear cut, the displacement limit and the quadratic cuts.
Python predictions of path survival agree with the native solver in
all 64 comparisons. The ablations mask selected rows in the replay.
These results use a fresh basis at each of the two known orientations.
Changing the column order can change which failure appears first.

At both the leader and leader plus 3e-10 the twelve established paths
first fail row 69 with 15 variables left. Omitting that row exposes
row 61 with nine variables left. Removing both rows allows all twelve
paths. Suppressing the pair inequalities alone leaves the first failure
unchanged. Direct minimum enclosing circles on the two triples confirm
the obstruction.

| Wall row | Bodies | Direct radius for incumbent |
| ---: | --- | ---: |
| 69 | 2, 5, 11 | 2.9485269315991314 |
| 61 | 0, 2, 11 | 2.9485269268100436 |

These two supports were [known](../round21_report.md). This run
identifies their position in the released search. All twelve paths
pass polygon contact patch checks. At the alternate orientation,
all four paths first fail wall row 40 for bodies 1, 4, 6 with 18
variables left. Two of these four pass the patch checks. No new
packing was retained. The test covers only the selected paths.
See [raw diagnostics](../runs/r40a_trace/result.json).

## A lower bound using updated support directions

[support40.py](support40.py) recalculates each of the 55 reference
triples. For an arc let $p_i$ be the body center and $r_i=1$. For a
diameter endpoint let $p_i$ be the endpoint and $r_i=0$. At a trial
origin $o$ take the unit direction $n_i$ of $p_i-o$. For an arc,
verify that $n_i$ belongs to the curved half. Then $p_i+r_i n_i$
is a point of the body.

For any enclosing circle with center $c$, its radius satisfies
$R\ge n_i\cdot(p_i-c)+r_i$ by the projection inequality. For any
nonnegative weights with $\sum w_i=1$ and $\sum w_i n_i=0$, summing
eliminates the unknown center and gives

$$
R\ge\sum_i w_i(\|p_i-o\|+r_i).
$$

For a triple let $M$ have rows $(n_i^T,1)$ and let
$b_i=\|p_i-o\|+r_i$. For nonsingular $M$, its inverse's last row is
the weight vector. Reject negative weights. The last entry of
$M^{-1}b$ gives the bound. Its first two entries give the Newton
increment in $o$ for the three equal-distance equations
$\|p_i-o\|+r_i=R$. Updating the directions and weights after a step
therefore reuses the same computation. Each eligible bound holds for
every circle center independently of Newton convergence. The proof
uses real arithmetic and exact directions. These floating-point
measurements do not certify a radius or a bound on the pinned score.

We used two printed controls and six archived round 39 files. Each
file was translated and rotated into the chart of body 1 solely to
compare support constraints. The largest absolute discrepancies from
the independent numerical enclosing radius were 2.836e-9 using the
old normals, 7.02e-14 using normals recomputed about the chart origin
and 5.69e-14 after one Newton update. These selected examples do not
give a uniform error guarantee. See [the eight records](../runs/r40a_support/result.json).

## Reproduction

Run from the puzzle directory in a disposable checkout with both
r40a run directories absent. Use the locked project environment and
the [round 14 geometry dependencies](../r14b/README.md).

```sh
export PYTHONPATH=experiments/r39:experiments/r38:experiments/r37:experiments/r36:experiments/r35:.cache/r14-geometry:experiments:experiments/r14b:experiments/r15:experiments/r17b:experiments/r28:experiments/r19:experiments/r21:experiments/r23:experiments/r24:experiments/r25:experiments/r26:experiments/r27:experiments/r29:experiments/r30
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
.venv/bin/python experiments/r40a/trace40.py
.venv/bin/python experiments/r40a/support40.py
```

The trace script now uses a set literal in the loop over failed rows.
Reconstruct its original source hash using

```sh
sed 's/sorted({worst, \*violated.tolist()})/sorted(set([worst, *violated.tolist()]))/' experiments/r40a/trace40.py | sha256sum
```

Run `.venv/bin/pytest -q tests/test_trace40.py` from a fresh shell.
