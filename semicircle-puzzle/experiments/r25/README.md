# Repair tests

Follow [arm A](../runs/r25a_box/README.md) for rational verification.
For B and C use the [round 23 environment](../r23/README.md) and
run the commands below at the project root. The audit reads the
archived optimization results. Keep the two original B output
directories when doing a replay. To regenerate B in place of a replay,
use a separate checkout without those outputs.

```sh
export PYTHONPATH="experiments/r25:$PYTHONPATH"
.venv/bin/python experiments/r25/conflicts.py experiments/runs/repeat25b
for seed in 2501 2502 2503
do
    .venv/bin/python experiments/r25/tilts.py "$seed" --run-id "repeat_$seed"
done
```

The original B commands used `experiments/runs/r25b_conflicts` as
the output and then `.venv/bin/python experiments/r25/analyze.py`.
The [results](../round25_report.md) separate numerical relaxations
from verified claims. Time limits can change incumbent assignments.
