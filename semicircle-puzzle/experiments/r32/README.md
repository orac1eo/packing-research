# Signed angles after quarter turns

Start with the [round 31 exports](../r31/README.md), including the
round 23 variables. Use an unused directory for each experiment.

```sh
export PYTHONPATH="experiments/r32:$PYTHONPATH"
.venv/bin/python experiments/r32/local32.py experiments/runs/repeat32local
.venv/bin/python experiments/r32/pilot32.py 0 experiments/runs/repeat32control
for seed in 3201 3202 3203 3204
do
    .venv/bin/python experiments/r32/pilot32.py "$seed" "experiments/runs/repeat_$seed"
done
.venv/bin/pytest -q tests/test_turns32.py
.venv/bin/python experiments/verify_final.py
```

The input order is the one recorded in each pilot manifest. The local
test recenters by an integer translation before constructing rational
wall cuts. Each pose has 27 choices. The pair tables use padded contact
polygons, so an empty search is numerical evidence. The larger searches
fix body 1 per orientation. Each compared tilt is held constant during
one tree search. The two secant rows replace the linearized allowance
at the rounded base. The slopes in the remaining columns still come
from the local fit. The rotation code skips angles that approach the
signed chart boundary. An empty finite tree does not exclude motion
outside its residual ball.
