# Contact area budget experiments

Use the locked environment, optional geometry libraries from
[round 14](../r14b/README.md), and the [round 23 environment exports](../r23/README.md).
The four pilots read the archived round 30 integer schedule and the
round 31 A measurements. Compare fresh output using the cases arrays,
which exclude run times. Each run requires a new directory.

```sh
export PYTHONPATH="experiments/r31:experiments/r30:experiments/r29:experiments/r28:experiments/r27:experiments/r26:experiments/r25:$PYTHONPATH"
.venv/bin/python experiments/r31/slack.py experiments/runs/repeat31slack
.venv/bin/python experiments/r31/pricing.py experiments/runs/repeat31price
for seed in 3101 3102 3103 3104
do
    .venv/bin/python experiments/r31/pilot31.py "$seed" "experiments/runs/repeat_$seed"
done
.venv/bin/pytest -q tests/test_pricing31.py tests/test_repair31.py
```

The [proof commands](../r31b/README.md) use a separate import path.
Original pilot hashes precede the replacement of dictionary constructors
with literals by Ruff. The first diagnostic also used the absolute script
path in its source list. Archived paths are relative to the puzzle directory.
Replays after formatting reproduce the audit and calibration arrays.
The pilot schedule visits 2,000 ranked frames per block, grouped by
angle within each block. Timed prefixes may vary with the host.
