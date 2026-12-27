# Joint supports and local integer exclusions

At radius **2.9485269238856113** or smaller, the relative seven-step
box around [round 15](../../solutions/round15_official.json) admits
no feasible configuration in the [round 17 model](../r17c/README.md).
Every pair of ideal 4096-vertex polygons must intersect in area at most
10⁻⁶, and the true half-disks must fit into a common disk. The argument
does not control numerical errors in the judge or establish a global
optimum. The incumbent has genuine geometric overlap.

For each body i use the changes of its printed center coordinates
**minus the changes of center 1**, and the change of its printed angle.
Require the absolute value of each of these integers to be at most seven
in millionths of length or microradians. An arbitrary common translation
is allowed. Body 8's angle drops out of all inequalities, which were
verified over its entire interval. All indices start at zero.

[Round 40](../../solutions/round40_official.json) differs by a common
translation of (−18, 71) and a change of −1 to angles 3 and 7. Thus the
result also covers seven relative position steps and six angle steps
around round 40, with seven angle steps allowed on the other 13 bodies.
For absolute displacements of width three, relative changes are bounded
by six. The separate absolute width four and seven searches both timed
out. Their larger relative boxes include points outside the domains
where the cuts are justified. They yield no further exclusion.

## Support diagnostic

Fix the angle of body 1 and relative positions of bodies 2 and 11.
Vary both relative centers 0 and 5 in their 15 × 15 grids. The center
triangle test keeps 112 of 225 possibilities independently for each
body. Each test compares the squared circumradius of the acute center
triangle with (R − 1)² in rational arithmetic. This is a diagnostic
for the radial support hypothesis. No membership in that support is
assumed in the proof below.

Of the 12,544 joint choices, 12,467 fail a single weighted sum of
necessary conditions, even allowing continuous corrections elsewhere.
Integer branching closes the remaining 77 in 3,637 nodes. Independent
tests overcount because all contacts have to share the same surrounding
poses. The [stored survivors](../runs/r41a_joint/pairs.json) are the
four position changes before integer branching.

## Certificate

Combine the [round 26 cuts](../r26/README.md) with 17 certified
[angular slopes](../r34a/README.md) for pair 0–3. At each node, a
single-threaded LP minimizes the largest scaled row violation. Round
the nonnegative dual prices at scale 10⁶. For integer rows A x ≤ b,
box l ≤ x ≤ h and nonnegative weights w, let d = wᵀ A. Reject only
when

    Σⱼ min(dⱼ lⱼ, dⱼ hⱼ) > wᵀ b.

Every feasible point would satisfy the opposite inequality. If the
test fails, a fractional LP coordinate proposes the disjoint branches
xⱼ ≤ p and xⱼ ≥ p + 1. At a singleton, one violated row suffices.
The zero vector satisfies the control rows at the larger control radius.
The four [proof trees](../runs/r41a_proof/result.json) bypass the
triangle test entirely.

| Search | Nodes | Additional fixed coordinates |
| --- | ---: | --- |
| Anchored 7 | 9,023 | angle 1 and relative centers 2 and 11 |
| Relative 5 | 18,615 | none |
| Relative 6 | 24,753 | none |
| Relative 7 | 28,325 | none |

The gzip files record preorder traversals. A branch stores the variable
index and pivot plus max(7, width of that coordinate), each in one byte.
Byte 255 introduces one signed little-endian 32-bit weight per row.
Byte 254 denotes an infeasible singleton. The replay regenerates all
contact and wall inequalities, verifies the additional slope witnesses
and input pose differences, checks the tape hashes and validates every
split and sum with unbounded Python integers. It never solves an LP.

## Reproduction

From the puzzle root, use the locked Python environment. These commands
read the archived proof and test the verifier.

```sh
export PYTHONPATH=experiments/r41a:experiments/r34a:experiments/r31b:experiments/r29:experiments/r34:experiments/r26:experiments/r25:experiments/r17c:experiments
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 BLIS_NUM_THREADS=1
.venv/bin/python experiments/r41a/check41.py r41a_proof
.venv/bin/pytest -q tests/test_joint41.py
```

To regenerate the runs, use a disposable checkout where the four
r41a output directories are absent, with the same exports. CPU-limited
prefixes and LP choices can differ across machines.

```sh
.venv/bin/python experiments/r41a/branch41.py
.venv/bin/python experiments/r41a/prove41.py
.venv/bin/python experiments/r41a/absolute41.py
.venv/bin/python experiments/r41a/check41.py r41a_proof r41a_verify
```

The four runs used 262.14 CPU seconds of the 300 allocated. The full
replay took 54.65 CPU seconds, exceeding its 45-second estimate by
9.65 seconds. The absolute search manifest includes an earlier hash of
the verifier, which was being extended during that search. The search
does not import the verifier. The replay manifest records its final hash.
