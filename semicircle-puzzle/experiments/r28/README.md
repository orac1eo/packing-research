# Full wall checks for profiled orientations

Use the locked environment, C++17 and the [round 23 exports](../r23/README.md)
with the optional lattice reduction dependency. The pools are the
archived inputs from rounds 23 and 24. Run from the puzzle root.

```sh
export PYTHONPATH="experiments/r27:experiments/r26:experiments/r25:$PYTHONPATH"
.venv/bin/python experiments/r28/calibrate28.py experiments/runs/repeat28calibration
.venv/bin/python experiments/r28/patch28.py experiments/runs/repeat28patch
for seed in 2801 2802 2803 2804 2811 2812
do
    .venv/bin/python experiments/r28/pilot28.py "$seed" --run-id "repeat_$seed"
done
.venv/bin/pytest -q tests/test_round28.py
.venv/bin/python experiments/verify_final.py
```

The repair script uses the archived calibration cases so that the
selection is reproducible. Each case identifies a frame, tilt branch
and maximum local area, with a matching tolerance of 10⁻¹³ in area.
A different grid with the same maximum can be selected when the
enumeration order changes. The repair uses the round 24 patch tables
and the round 16 wall projections. Its exclusions are numerical.

## Coordinates and stopping rules

Hold the five profiled centers, angle 1 and angle 9 fixed in each
frame. The round 15 model also fixes angle 8 for the enumeration.
Link the increments of angles 0 and 3 after choosing a relative tilt.
This leaves 31 free integers. Pad the triangular factor to size 40
with nine unit pivots and zero target entries. A residual radius below
one forces all nine additional integers to zero. A final geometric
check can adjust angle 8 by up to three grid steps.

Let M lift the 31 integers to all 45 position and angle variables,
U denote the unimodular basis change, and F the weighted fit.
Compute F M U = Q R. If t = R z − y, a linearized physical
constraint A M U z ≤ b becomes

    J t ≤ b − J y,    J = (A M U) R⁻¹.

The triangular solve includes the small angle derivatives even in
rows omitted when fitting the lattice. Each call tests all 30 contact
inequalities and all 55 balanced triples with numerical allowances.
The residual metric and the linearization limit coverage. Neither a
complete pass nor a failure proves anything about global optimality.

Within each ranked block the pilots sort angles and split the
ordered list into contiguous shards. Timed runs may stop in the
middle of a block. The two displaced runs use different pools.
To reconstruct a prefix, take the first recorded number of frames
from `pilot28.order` with the matching manifest arguments. Reuse
the previous basis within 850 microradians. The first frame forces
a fresh basis. The retained files and the invalid near misses are
separate. Never submit a rejected diagnostic file.

The supplemental negative control reads the six archived pilot
results and selects the least maximum area among saved below-target
rejections. Use the original proof environment for this command.

```sh
export PYTHONPATH=experiments:experiments/r25:experiments/r17c
.venv/bin/python experiments/r28/negative.py experiments/runs/repeat28negative
```
