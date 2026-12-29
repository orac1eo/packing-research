# Support bands and remaining task identifiers

The [angle 8 study](../r47b/README.md) and [group exchanges](../r47c/README.md)
are independent. To reproduce the two scheduling arms use a checkout
with their outputs absent and the [optional package](../r14b/README.md)
installed.

```sh
export PYTHONPATH=experiments/r45:experiments/r44:experiments/r43:experiments/r42:experiments/r41:experiments/r40:experiments/r39:experiments/r38:experiments/r37:experiments/r36:experiments/r35:.cache/r14-geometry:experiments:experiments/r14b:experiments/r15:experiments/r17b:experiments/r28:experiments/r19:experiments/r21:experiments/r23:experiments/r24:experiments/r25:experiments/r26:experiments/r27:experiments/r29:experiments/r30
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export PYTHONPATH=experiments/r45b:$PYTHONPATH
export PYTHONPATH=experiments/r46:$PYTHONPATH
export PYTHONPATH=experiments/r47:$PYTHONPATH
.venv/bin/python experiments/r47/exposure47.py
for seed in 4701 4702 4731 4732
do
    .venv/bin/python experiments/r47/pilot47.py "$seed" &
done
wait
.venv/bin/python experiments/r47/counts47.py
.venv/bin/pytest -q tests/test_schedule47.py
```

Individual pilots accept `--out` with a fresh directory. Timed prefixes
depend on machine load. The archived arrays preserve actual integer
task identifiers. One identifier is six times the physical core index
plus a relative tilt rank. The two charts have different banks.

The support schedule gives precedence to the narrow band, retains
the previously unseen broad identifiers and then includes other tilts
of the same selected cores in their original priority order. A pilot
may stop inside a sorted block. The second schedule excludes all these
cores plus the earlier wide-window visits listed in `visits`.
Those seven previous schedules do not cover all historical runs.

The design diagnostic computes conditional volume at the leading
radius with the round 41 fixed-translation model. It checks totals
against both archived branch totals. A task's entire modeled volume
counts once upon visiting the identifier, regardless of its residual
ball, pruning caps and the actual fraction explored. This quantity is
a scheduling heuristic. Earlier narrow visits can overlap the new
search. The final identifier check uses the actual arrays from the
four pilots without a second volume computation.
