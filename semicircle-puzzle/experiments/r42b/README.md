# Local repair of the alternate graph

The [rejected grid](../runs/r41d_s4113/rejected.json) has a computed
enclosing radius of 2.948526904838364 and fails three official pair
checks. At **2.9485269238856113** or less there is no repair within
**three relative position steps and seven angle steps**, under the
[ideal polygon and true containment model](../r17c/README.md).
A separate test excludes two absolute steps on every coordinate.
These local results do not bound the numerical judge's roundoff or
more distant configurations. The accepted round 40 file remains in use.

Write the center increments in millionths of length after subtracting
the increment of center 1 from every increment. Bound both components
independently. Each angle change is in microradians and all 15 angles
vary independently, including angle 8. A translation of all centers
preserves geometric feasibility, so we can take center 1 as stationary.
In the absolute test the range of each coordinate increment must also
be at most four, exactly the condition for translation into [−2, 2].
The absolute test permits relative changes as large as four.

## Which rejected contacts matter?

With all relative positions and angles in [−3, 3], the three violated
rows have a unique minimal conflicting subset **{4–10, 12–14}** given
the other necessary conditions. Dropping 9–14 still leaves an
infeasible system. Dropping either of the other two admits an integer
point violating just that row. These are controls in a relaxation.
They do not certify geometric feasibility after that deletion.
The direct search dropping 12–14 timed out. Its control came from a
search dropping both 9–14 and 12–14, then checking the 9–14 inequality
and every other retained row at that witness. All indices start at zero.

| Relative center width | Angle width | Dropped contact | Domain nodes | Reversible nodes |
| ---: | ---: | --- | ---: | ---: |
| 3 | 3 | 9–14 | 18,479 | 49,783 |
| 3 | 7 | none | 46,363 | 166,865 |

## Construction and verification

The [30 detected contacts](../runs/r42b_cuts/cuts.json) were recovered
from all 105 pairs. Numerical gradients propose inequalities. The
[round 31 certificate](../r31b/repair31.py) verifies lower bounds on
intersection area for all violating translations at each integer
relative tilt. It uses inner polygons and the relative-rotation bounds
from rounds 17 and 29. Two nearly parallel diameter contacts contribute
[24 extra rows](../runs/r42b_local/extra.json), 18 for 0–3 and six for
8–9. Add 55 balanced wall triples. Recompute the [integer dual
projections](../r26/README.md) after each deletion. Deleting a row
without recomputing would leave derived bounds that could depend on it.

The [first search](../runs/r42b_local/result.json) exhausted the time
limits for coordinate branching at widths seven, four and two. It
produced no proof tapes. The optional replay42.py tape checker applies
only to a future run that produces tapes. The [pose search](../runs/r42b_domain/result.json)
keeps the three coordinates of each body together. It regenerates
the area and wall certificates before using round 34's finite domains.
Widths four and five timed out. The [contact ablations](../runs/r42b_sensitivity/result.json)
and [second solver](../runs/r42b_confirm/result.json) use the same
certified rows and different integer traversals. At most 735 pose
choices arise per body. Three blocks contribute at most nine products
per row. The coefficient and cap checks of 10¹⁵ and the maximum
coordinate magnitude of seven keep intermediate sums within int64.

## Reproduction

Use the locked environment from the repository root and a C++17 compiler.
Check the stored cuts and completed base cases with the following commands.

```sh
export PYTHONPATH=experiments/r41a:experiments/r34a:experiments/r31b:experiments/r29:experiments/r34:experiments/r26:experiments/r25:experiments/r17c:experiments
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 BLIS_NUM_THREADS=1
.venv/bin/python experiments/r42b/domains42.py --check
.venv/bin/pytest -q tests/test_repair42.py
```

To regenerate all five runs, use the same exports in a disposable
checkout without the r42b output directories. Branching order and timed
prefixes may differ across hosts. The recorded runs used 232.08 CPU
seconds of the 260 allocated.

```sh
for step in generate42 local42 domains42 sensitivity42 confirm42
do
    .venv/bin/python "experiments/r42b/$step.py"
done
```
