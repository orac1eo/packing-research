# Competing supports and simultaneous contact deficits

At a node let the remaining residual coordinates be x with squared norm
at most L and remaining inequalities Hx ≤ r. For any nonnegative vector
λ, feasibility requires max(0, −λᵀr)² ≤ L ‖Hᵀλ‖² by Cauchy–Schwarz.
After testing rows separately, use λⱼ = max(0, −rⱼ) / max(‖Hⱼ‖², 10⁻¹⁶)
on the unassigned coordinates. Two opposite violated rows can exclude a
node even when either alone is repairable. The floating-point test adds
relative and absolute allowances. It only addresses the search relaxation.

## Reproduction

Install the round 14 geometry dependencies and use a C++17 compiler.
Run from the puzzle root. The support scan verifies the source grid.
The comparison writes to a fresh directory. The committed D bank includes
the projection digest and the offset (20, 1) between coordinate frames.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export PYTHONPATH=.cache/r14-geometry:experiments:experiments/r14b:experiments/r15:experiments/r17b:experiments/r19:experiments/r21
.venv/bin/python experiments/r21/support.py
.venv/bin/python -c 'import compare; from pathlib import Path; compare.OUT=Path("experiments/runs/repeat21b"); compare.main()'
for seed in 2101 2102 2103 2104 2111 2112
do
  .venv/bin/python experiments/r21/pilot21.py "$seed" --run-id "repeat_$seed"
done
.venv/bin/python experiments/verify_final.py
```

For B the first comparison predates adding the displaced-reference and
variable-dimension hooks to the shared classes. The [replay](../runs/r21b_compare/replay)
uses the final code. The sampled frames include the incumbent orientation
at index 37611, indices 0 through 63 and every thousandth from 1000 to
64000. A digest includes the leaf count of each call and its integer rows
in traversal order.

For C use displacements (±850, 0) and (0, ±590) from the restored
coordinates (450, 110) in the two soft modes. Fit at each displaced
reference and update the cost of the three relative angles of 0 and 3.
The angular correction uses the finite-width model of round 19. The
time limit changes the last visited frame with machine load. Row 30
of the diagnostic histogram is the largest combined wall deficit.

For D, `bank21.py` regenerates the bank in place after the incumbent
control passes. The preliminary `setup.txt` tried the same prescribed
center control separately at each displaced reference with radius 0.079
and a 200,000 node limit per tilt. Only the central fit recovered the
incumbent in this check. The wider D runs use that central fit.
See [the report](../round21_report.md) for scope and results.
