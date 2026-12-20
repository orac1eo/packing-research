# Round 23 A — support radius diagnostic

No new packing was generated. The independently constructed round 15 grid
remains the positive control. Its three supporting arcs give radius
2.9485269315991312, about 1.1823 × 10⁻¹³ above the official score.
Index 37611 in the round 15 bank and offset (20, 1) from the restored
center 5 recover that result. A tolerance of 10⁻¹³ misses this control.

Hold centers 2 and 11 fixed at each of the 200,000 round 15 anchors.
For target R take the center of the circle of radius R − 1 through
those two points nearest the origin. Sweep the larger tangent component
at body 5 from −480 to +480 grid steps relative to the (450, 110)
restoration. Solve the circle equation for the remaining coordinate,
using the nearer branch. Keep roots within 0.00002 grid steps of an
integer and recompute the circumradius from integer squared distances.
Test the exact half-disk containment formula numerically for bodies 1,
8 and 9 at that circumcenter.

The table counts matches to each scalar after containment. One probe
examines 192,200,000 grid lines. The ten comparison probes shift the
leading scalar by ±k × 3.13 × 10⁻¹⁰ for k from 1 to 5.

| Absolute tolerance | Round 15 | Leading scalar | Comparison mean | Comparison range |
| --- | ---: | ---: | ---: | ---: |
| 10⁻¹² | 161 | 232 | 194.3 | 156–230 |
| 10⁻¹³ | 15 | 19 | 20.6 | 11–31 |
| 10⁻¹⁴ | 3 | 0 | 2.5 | 0–9 |

Coincidences are common. Several matches have identical triangle radii
in different frames, so the counts are correlated. The scalar alone
cannot establish the identity, geometry or feasibility of a packing.

[shortlist.npy](shortlist.npy) contains the 232 marker rows with the
seven round 15 columns followed by integer offsets of center 5.
[marker.json](marker.json) gives the zero-based bank indices and the
signed difference between one plus circumradius and the leading scalar.
[ranking/marker.json](ranking/marker.json) adds the shortlist row number
and a continuous projection for each of three angle differences. This
uses the round 21 fit, all 41 contact and wall inequalities, a radius
allowance of 0.0004 grid steps and a ±1,200 box on free increments.
The objective maximizes the minimum weighted slack on movable contacts
except the three supporting walls. Positive slack occurs for 68 of 232
marker rows and 54 of 161 control rows, with the known grid ranked
13th by this criterion. This is a linear approximation with no test of
integer completion.

The initial scan, ranking and scan replay took 45.887 CPU seconds and
46.268 wall seconds in total on one thread. The replay after Python
lint fixes reproduced both lists and the NumPy file byte for byte and
all probe results except timings. The [replay manifest](replay/manifest.json)
contains the final source hashes.

## Reproduction

Use the [round 21 environment](../../r21/README.md) with a C++17 compiler.
Run these commands from the puzzle directory with an unused output path.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
export PYTHONPATH=.cache/r14-geometry:experiments:experiments/r14b:experiments/r15:experiments/r17b:experiments/r19:experiments/r21
.venv/bin/python experiments/r23/radius.py experiments/runs/repeat23a
.venv/bin/python experiments/r23/radius_rank.py experiments/runs/repeat23a
.venv/bin/pytest -q tests/test_radius23.py
```
