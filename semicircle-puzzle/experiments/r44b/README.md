# Fresh starts in round 44

A fan places 10 or 11 centroids at nearly equally spaced azimuths. The
normals alternate obliquely or have a common sense of rotation, with a
uniform-angle variant. To place each center, slide its centroid along
its ray until the farthest arc point or diameter endpoint touches the
radius 2.95 wall. Interior centroids are uniform in a disk of radius
1.42. The control draws all 15 disk centers independently in the radius
2.6 disk and all angles uniformly. Neither method reads earlier layouts.

Each block picks the lowest soft radius among eight starts, then
tries 248 moves. Both chains draw the same proposal indices, noise and
acceptance thresholds at each hop. A quarter of proposals approximately
rotate neighboring bodies around their centroids. The others kick
one to three labels. Independent restarts prevent a whole run from
getting trapped at one particular minimum, at the cost of shorter walks.
The C quadratic penalty radius guides the search only. Each pool keeps
up to 32 representatives distinguished by sorted distances between
centers and between centroids. This heuristic can merge different
packings. The last partial block counts toward the best but is omitted
from matched block summaries.

The diagnostic fits up to six representatives per pool with SLSQP.
It uses signed pair gaps and checks both diameter endpoints. The
continuous results use a positive numerical margin and have no interval
certificate. At clearance below 0.0001 the unlabelled graph is compared
to both strict round 36 witnesses. These controls enter only after
search. To estimate tolerable penetration, displace each near pair
independently along its separating axis and bisect to a polygon
intersection of 0.94 × 10⁻⁶. Subtract the estimated depth from a gap
of 2 × 10⁻⁶, refit jointly and round to the principal angle grid.
Each retained grid has a CLI score, SHA-256 and independent audit in
[the diagnostic directory](../runs/r44b_check).

## Replay

Run the pilots in two processes. A fresh suffix prevents overwriting
archived results. Remove the step limits for time-based runs. A loaded
machine may reach the time limit before the archived step count.
The diagnostic uses a shared CPU allowance so it can screen fewer
representatives on a slower machine.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
.venv/bin/python experiments/r44b/starts44.py 4411 --steps 1121 --suffix _replay &
.venv/bin/python experiments/r44b/starts44.py 4412 --steps 1130 --suffix _replay &
wait
PYTHONPATH=experiments .venv/bin/python experiments/r44b/check44.py --suffix _replay
.venv/bin/pytest -q tests/test_starts44.py
.venv/bin/ruff check experiments/r44b tests/test_starts44.py
```

The checked-in pilot source folds a minimum into one line and uses the
Python 3.11 UTC alias. To recover the original source hash in both pilot
manifests without modifying the working tree, use

```bash
patch -s -o - experiments/r44b/starts44.py < experiments/r44b/pilot.patch | sha256sum
```

## Outcome

| Seed | Start | Trials | Best numerically separated radius | Valid printed radius |
| --- | --- | ---: | ---: | ---: |
| 4411 | Fan | 1,121 | 2.969097262695467 | 2.968885579851128 |
| 4411 | Random | 1,121 | 2.9639334281236707 | 2.963759141419656 |
| 4412 | Fan | 1,130 | 2.962007293611864 | 2.9618341416103844 |
| 4412 | Random | 1,130 | 2.9692602204417846 | 2.969010069383003 |

The fans won five of eight initial comparisons and four after hopping.
None of 18 continuous fits matched a reference graph, and none came
within 0.0001 of the certified strict construction. The best continuous
fit was step 937 of the second fan pilot. It had 30 near pairs at
the cutoff. All four printed candidates passed local scoring with
true positive-area overlap. The [best printed file](../runs/r44b_check/r44b_s4412_fan.json)
remains well above the accepted score. These short walks give no
evidence that the structural start reliably outperforms the control.
A longer walk with fewer forced restarts could test whether the
256-step blocks end before the chain reaches more competitive minima.

The two pilots used 296.24 and 296.15 wall seconds, respectively, and
173.09 and 178.92 CPU seconds. Diagnostics including child processes
used 165.69 wall and 112.73 CPU seconds. The arm used 464.75 measured
CPU seconds in total.
