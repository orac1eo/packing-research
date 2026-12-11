# Round 4A archived-state shortlist comparison

The graph and proxy shortlists tied at `2.9486427827228057`. Both selected the same verified
configuration from seed 43, `pool_0000.json`, with SHA-256
`673041687b906a97d61894ec8a26ed10e335559e86a7bb3e737b7ff5f56ca533`. The independent audit
found minimum clearance `-4.0206008880883104e-5` and a largest official polygon intersection
area of `4.7428226476244897e-7`. The candidate is officially valid and has geometric overlap.

The screen classified all 11,524 archived states into 35 contact-graph isomorphism classes at
a signed-clearance cutoff of `1e-3`. The proxy shortlist used ranks 0–3 in a single class.
The graph shortlist used ranks 0, 4, 6 and 9 from four classes. After the same ten tolerance
polish rounds per state, all eight members returned officially valid candidates. The four proxy
outputs had the round-1 graph. Three graph-shortlist outputs had the round-1 graph, and one
retained a different graph. Rounded iterates later in some individual polishes exceeded the
official area limit. The scores describe this fixed refinement budget.

The post-hoc screen diagnostic found that all 35 representative graphs were still pairwise
nonisomorphic after stripping their edge labels. The post-hoc polished-graph comparison showed
that rank 6 (seed 44, `pool_0000.json`) recovered the public witness's 30-edge contact graph from
an independent random-start archive. At signed-clearance cutoffs `1e-4`, `1e-3`, and `2e-3`, its
graph matched the public witness and differed from the round-1 construction both with and
without edge labels. Its officially valid radius was `2.948658055437148`, and its minimum
clearance was `-2.0910170201671185e-5`. Its SHA-256 is
`cd9f37e75f1f2e9891c21e9ff97f59785fd4c7a27d5ff79c0f8d30714e34d404`.

| Run | Budget (s) | Wall (s) | CPU (s) | Output |
| --- | ---: | ---: | ---: | --- |
| `r4a_pool_screen` | 300 | 24.794 | 18.038 | 35 groups |
| `r4a_pool_diverse` | 120 | 44.185 | 47.148 | 2 polished graphs |
| `r4a_pool_proxy` | 120 | 38.470 | 40.737 | 1 polished graph |

## Reproduction

The three manifests contain the commands used, code and input index digests, and fixed budgets.
Each refinement directory preserves its selected input states byte for byte. To rerun both
refinements from those inputs in fresh output directories, execute from the repository root.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
.venv/bin/python experiments/r4_pool.py declare --stem r4a_pool_replay
for method in diverse proxy; do
    source_dir="experiments/runs/r4a_pool_${method}"
    replay_dir="experiments/runs/r4a_pool_replay_${method}"
    cp "$source_dir"/inputs.json "$source_dir"/state_*.json "$replay_dir/"
    timeout 120s .venv/bin/python experiments/r4_pool.py "$method" --stem r4a_pool_replay \
        > "$replay_dir/run.log" 2>&1
    cmp "$source_dir/candidate.json" "$replay_dir/candidate.json"
done
```

With the complete archival pools present, the `screen` command can also run against the fresh
stem before refinement to rebuild both shortlists. The full rank-to-class assignments from the
original screen are in `assignments.tsv`. The standalone diagnostic scripts and their results
are in `unlabelled.json` and `../r4a_pool_diverse/contact_comparison.json`.
