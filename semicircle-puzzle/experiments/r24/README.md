# Alternative fixed centers and polygon checks

Start at the puzzle root with the path and thread exports from
[round 23](../r23/README.md). The scan requires C++17 and the archived
round 23 combined pool. The commands below use fresh output paths.
The replays read their archived input records so that the samples
remain fixed when a preceding run is time limited.

```sh
.venv/bin/python experiments/r24/rescan.py experiments/runs/repeat24a
for seed in 2401 2402 2403 2411 2412 2413
do
    .venv/bin/python experiments/r24/pilot24.py "$seed" --run-id "repeat_$seed"
done
for script in controls frontier repair rejections
do
    .venv/bin/python "experiments/r24/$script.py" "experiments/runs/repeat24_$script"
done
.venv/bin/python experiments/verify_final.py
```

The scan uses the round 15 price at a radius increment of 0.37412
microunits with extra allowances 0.001, 0.00065 and 0.00135 for
(1,11), (9,11) and (2,9). Each orientation contributes up to four
tuples below 0.192. An integer key encodes the angle of 1, four signed
center offsets in the 5 by 5 codebook and the tilt offset of 9.
Exclude previously stored keys before repricing at the displaced
reference. This is a heuristic filter, including the small allowances.

Each pilot enumerates the triangular fit with the joint cut and three
tilts. It sends every returned integer leaf to polygon patches at the
30 contacts and, on an area pass, the half-disk enclosing circle. It
can try six adjacent angles for 8 if only contacts involving 8 fail.
Only the frozen scorer checks the complete file for official validity.

The [frontier rows](../runs/r24d_frontier/leaves.json) record the bank
index, tilt index, leaf index, quadratic decision, radius estimate,
maximum measured contact area and worst contact index. The monitoring
script later renamed unused local variables. The [rejections](../runs/r24d_rejections)
are intentionally invalid research artifacts and must never be submitted.
