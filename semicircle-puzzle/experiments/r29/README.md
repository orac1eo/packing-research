# Coupled curvature and a local obstruction

See [the exact proof](../runs/r29b_body/README.md) for independent
reproduction of the conditional exclusion. For the numerical arms,
start with the [round 23 exports](../r23/README.md).

```sh
export PYTHONPATH="experiments/r28:experiments/r27:experiments/r26:experiments/r25:$PYTHONPATH"
.venv/bin/python experiments/r29/stress29.py
.venv/bin/python experiments/r29/check29.py experiments/runs/repeat29a
.venv/bin/python experiments/r29/pilot29.py 0 experiments/runs/repeat29control
for seed in 2901 2902 2903 2904
do
    .venv/bin/python experiments/r29/pilot29.py "$seed" "experiments/runs/repeat_$seed"
done
.venv/bin/pytest -q tests/test_curve29.py tests/test_body29.py
```

The model uses 31 free integers and 85 affine tests from round 28.
Two extra slacks carry the coordinates in the soft basis of round 17.
For a suffix assignment let a be the current two-vector of soft
coordinates and B the map from the remaining residual vector u into
these coordinates. If ‖u‖ ≤ r, the movement along any unit eigenvector
is bounded by δ = r ‖B‖_F. For an eigenvalue λ and current projection
p use the following lower bound on that component of the fitted cost.

* For λ ≥ 0 use λ max(0, |p| − δ)².
* For λ < 0 use λ (|p| + δ)².

Sum the two bounds. Reject only if even the remaining linear allowance
plus the modeled error tolerance falls below this sum. Slots 87–95
hold extra inequalities from nonnegative combinations with a positive
semidefinite fitted matrix. Any unused slots are constant. This test
bounds the fitted quadratic. The fit itself has no rigorous global
error estimate. All improvements require direct scoring.

The original pilots skipped tests of rows with slack above tolerance
plus 0.6 even at leaves. The corrected implementation only skips those
rows at positive depth. The final matched and control manifests record
the revised source. The historical pilots and the retry used the previous
source. To reproduce that version replace the condition
`k > 0 && s[i] > q[5] + 0.6` with `s[i] > q[5] + 0.6` in a separate
checkout. The archived hash starts with `8bdfae5b`.
