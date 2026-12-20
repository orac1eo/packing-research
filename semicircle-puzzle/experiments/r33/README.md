# Joint release experiments

Use the [exact proof instructions](../r33a/README.md) in a separate
shell. For the numerical runs, apply the round 23 and round 31
environment exports in [round 31](../r31/README.md) first.

```sh
export PYTHONPATH="experiments/r33:experiments/r32:$PYTHONPATH"
.venv/bin/python experiments/r33/release.py experiments/runs/repeat33b
.venv/bin/python experiments/r33/free.py 0 experiments/runs/repeat33control
for seed in 3301 3302 3303 3304
do
    .venv/bin/python experiments/r33/free.py "$seed" "experiments/runs/repeat_$seed"
done
.venv/bin/pytest -q tests/test_free33.py
```

Use new directories for all runs. Outcomes of time-limited integer
programs and the final angular prefix can depend on machine speed.
The extension inherits the round 32 relative-angle correction but
constructs the signed grid in the frame of body 1. Ranking retains
the first occurrence of each orientation and groups blocks of 2,000
by angle. No fixed relative center choices from the ranking are used.
