# Round 15 — Second place from an angle absent in both earlier lists

The [accepted file](../solutions/round15_official.json) scored
**2.948526931599013** and moved us from [fourth](leaderboard_r14_end.json)
to [second of 50](leaderboard_r15_end.json) at 12:56 UTC on December 20,
2026. The third row has the same score. The first row is lower by
7.7134017 × 10⁻⁹. Our score is 1.9313539 × 10⁻⁸ below the attributed
public control at 2.948526950912552. No public coordinates entered the
search. Equal radii do not identify the underlying poses.

## Evidence

* [Search declaration](round15.md) and [ledger](results.tsv)
* [Winning manifest](runs/r15b_s1501/manifest.json), [integer correction](runs/r15b_s1501/grid.jsonl) and [audit](runs/r15b_s1501/audit.json)
* [Clean recheck](round15_validation.json), [public validation](runs/r15b_s1501/server_validation.json) and [redacted receipt](submissions/submission_20261220T125546Z_3faebd23c662.json)

| Hypothesis | CPU s | Wall s summed across pilots | Frames | Best pinned radius |
| --- | ---: | ---: | ---: | ---: |
| A, profile the translation | 126.27 | 21.66 | 6,283,185 | No poses submitted |
| B, unshifted reference | 1257.19 | 1258.51 | 171,634 | 2.948526931599013 |
| C, restored reference | 1256.89 | 1258.51 | 171,489 | 2.9485269535041687 |

A used six concurrent native calls, one per shard. B and C used three
single-threaded workers each. Total search CPU time was 2,640.35 s.
The arms used the same strided lists with slightly different stopping
points. Each worker tightened its cutoff after improvements. B rejected
85 of 99 predictions on area and C rejected 193 of 220. The observed
rejection rate did not improve after restoration. Two workers found no
improvement. All six improving files replayed with identical bytes and
passed independent audits. Only the best went to the submission API.

## Eliminating the common translation

Use the five centers and relative choices in [round 14](r14c.md).
For a fixed assignment let u contain the five wall allowances before
translation, N the outward wall normals in rows and w the wall stresses
of the block. Choose d to minimize wᵀ(u − Nd) subject to Nd ≤ u. The
optimal value equals

    max (w − λ)ᵀu    over λ ≥ 0 with Nᵀλ = Nᵀw.

This follows from the dual of maximizing (Nᵀw)ᵀd. The wall normals
lie in an open semicircle, so a feasible translation exists. The
objective is bounded below by zero. With two equations, a dual vertex
has at most two positive entries. There are six eligible pairs here.
The C++ scan prices each assignment by the maximum over these six
linear forms plus the six weighted contact allowances. Keep the
dominant angle 9 couplings on (1,9) and (8,9). Allow a numerical
slack down to −0.00005. An assignment price below 0.20 made the angle
eligible. This is a restricted ranking heuristic with local cuts.
There were 599,942 such angles and the best 200,000 were stored.

The winning frame was ranked 37,612. Angle 1 was 2.137960 radians.
It occurs in neither of the two earlier 8,192-angle lists. A comparison
with round 14 therefore combines the new translation objective and
broader coverage. The winning correction from the independent round
9 B state moved up to 140 grid steps. The projected score differed
from the official radius by 2.01 × 10⁻¹¹.

The largest official polygon intersection was 9.999051542612476 × 10⁻⁷.
The independent audit found true overlap above 1.00066 × 10⁻⁶.
The [support certificate](r15_support.py) places the true enclosing radius
of this overlapping configuration between 2.94852693159913 and
2.94852693159914. Centers 2, 5 and 11 have the circumcenter in their
convex hull with positive barycentric weights. Their outward radial
points are on the half disks even after angle changes up to 0.36 radians.
Keeping those relative centers fixes a lower bound on the true radius.
This does not bound a different contact graph or the strict optimum.

## Reproduce

Use the round 14 [optional dependency](r14b/README.md) and a C++17
compiler. The archived profile is sufficient for replay. To regenerate
the pool run the bank command in a fresh working copy without the
output directory. The first bank scan used one Python process with
six worker threads executing single-threaded C++ functions.

```bash
export PYTHONPATH=.cache/r14-geometry:experiments:experiments/r14b
python3 experiments/r15_support.py
for s in 1501 1502 1503 1511 1512 1513; do
    .venv/bin/python experiments/r15/search.py "$s" --replay
done
.venv/bin/python experiments/r15/search.py 1501 --run-id repeat_1501
.venv/bin/python experiments/verify_final.py
```

The regeneration command is `.venv/bin/python experiments/r15/bank.py`.
Compare the checksum against [the bank record](runs/r15a_bank/result.json).
