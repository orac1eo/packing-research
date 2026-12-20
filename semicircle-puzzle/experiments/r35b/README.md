# Round 35 B — exchange sectors of two independent packings

Each worker starts with random centers and normals. It keeps 36 states,
merging near matches when the sorted distances of the points
`p + 0.45 n` from the origin differ by less than 0.012 in maximum norm.
This is only a sampling heuristic. The graph comparison uses the actual
curved bodies.

After the first ten starts, 9% of proposals start over. The rest either
replace 4 to 11 bodies with a cap of equal size from a rotated parent
(55% conditional probability, ranked by centroid projection), or rotate
the inner 4 to 8 bodies and perturb their orientations. The first parent
is biased towards smaller radii. For three quarters of trials an extra
relaxation phase assigns each body a random offset and uses the sum of
the two offsets as a temporary pair clearance. This allows selected
contacts to compress while others open. All trials finish with the same
zero-margin penalty schedule.

The history records the relaxed radius variable, which can underestimate
the enclosing radius. From trial 10 onward an entry into the top twelve
triggers augmented-Lagrangian refinement. Each `layout_*.json` is an
unrounded optimizer checkpoint. It stores the analytic numerical MEC
and residual clearance. These diagnostics can retain overlap.

The control replays the ten initial starts per seed with and without
temporary offsets using identical input poses and relaxation budgets.
It compares the checkpoints by five rounds of graph color refinement.
Pairs within 0.0001 count as adjacent and wall contact within 0.0001
sets the initial vertex color. Different signatures distinguish threshold
graphs. Equal signatures do not prove isomorphism. Residuals and near
contacts can change a graph at this threshold. The reference is the
independent round 12 continuous construction, used only for comparison.

For each seed the control rounds the smallest numerical MEC checkpoint
whose minimum clearance is at least −0.000001. It calls the pinned CLI
and independent audit on that file. Only this file is a competition
candidate for the worker.

## Reproduction

Run from the puzzle directory. Use a fresh directory per replay. The
optional third argument of the search sets a trial count cap, useful
to replay a prefix on the same hardware. The 208 second loop cutoff
reserves two seconds within the 210 second budget for finishing a trial
and writing results. The exact number of trials depends on machine load.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
for seed in 3501 3502; do
  .venv/bin/python experiments/r35b/search.py "$seed" "experiments/runs/r35b_replay_$seed" &
done
wait
for seed in 3501 3502; do
  .venv/bin/python experiments/r35b/control.py "experiments/runs/r35b_replay_$seed"
done
```

The archived driver received only lint edits to dictionary syntax and the
UTC alias after launch. Recover the exact source matching the manifest
hash with the following command.

```bash
patch -s experiments/r35b/search.py -o /tmp/r35b_original.py < experiments/r35b/as_run.patch
sha256sum /tmp/r35b_original.py
```

## Outcomes

| Seed | Trials | Checkpoints | Signatures | Best checkpoint | Rounded pinned radius | Search CPU s | Control CPU s |
| --- | ---: | ---: | ---: | --- | ---: | ---: | ---: |
| 3501 | 6262 | 158 | 87 | [172](../runs/r35b_s3501/layout_172.json) | 2.9634993372447913 | 207.9624 | 6.0177 |
| 3502 | 6172 | 179 | 100 | [6010](../runs/r35b_s3502/layout_6010.json) | 2.9619490365268555 | 207.7857 | 7.2285 |

Across both seeds the 337 checkpoints yielded 173 distinct signatures.
None matched the independent round 12 signature at the chosen tolerance.
Both rounded files passed the pinned judge with true geometric overlap.
The best checkpoint had numerical radius 2.9619487964111495 and
minimum clearance −7.97 × 10⁻⁷ before rounding. Neither seed reached
the best known strict construction's radius even allowing this residual.

All twenty initial proxy values reproduced. Four starts already had
zero temporary margins. On the remaining sixteen, the offset phase
improved the proxy four times in seed 3501 and three in seed 3502.
This small control gives no clear evidence of a systematic benefit.
See the [3501](../runs/r35b_s3501/control.json) and
[3502](../runs/r35b_s3502/control.json) records for trial-level values,
timings, hashes, validation and graph comparisons.
