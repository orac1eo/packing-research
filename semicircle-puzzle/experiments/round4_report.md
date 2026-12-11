# Round 4: diversity of archived packings and paired local searches

Codex ran three parallel experiments with gpt-6.2-sol research agents.
All numerical work used ordinary local processes. The [predeclaration](round4.md)
sets the hypotheses and budgets. A wall-time cutoff makes trial counts sensitive
to machine load even at a fixed seed. B and C each used one seed per method.

## Archive screening

The two random-start archives supplied 11,524 relaxed states. At a signed
clearance cutoff of 0.001, exact graph isomorphism gave 35 classes. Even after
dropping contact feature labels the 35 representatives had different adjacency
graphs. These counts describe the states before polish. The four lowest proxy
radii belonged to one class. The first four distinct classes had zero-based
proxy ranks 0, 4, 6 and 9.

Ten identical tolerance-polish rounds per state gave the same best valid
radius, 2.9486427827228057, in both shortlists. The two best files are
byte-identical. All eight outputs passed the pinned judge. The four diverse
selections reached two different polished contact graphs and the proxy-only
selections reached one. Screening took 24.79 s of wall time, diverse refinement
44.19 s and proxy refinement 38.47 s.

The second polished graph came from seed 44 and scored 2.948658055437148.
Its contact graph matched Rory McMeekin's published witness at cutoffs 0.0001,
0.001 and 0.002, also when omitting edge labels. It differed from the round-1
strict seed under all six comparisons. The seed-44 manifest records a random
initialization. The public coordinates entered only the post-hoc comparison.
The witness scores 2.948526950912552 locally. This establishes independent
recovery of a known contact structure at a weaker score. The archive therefore
contains more than the single family inferred in the round-2 report.

The [screening notes](runs/r4a_pool_screen/notes.md) include the comparison,
saved input states and commands to replay both refinements from versioned files.
The [graph comparison](runs/r4a_pool_diverse/contact_comparison.json) identifies
the recovered seed, the published witness and the round-1 file.

## Paired searches

| Seed and method | Trials | Best pinned radius | Geometry |
| --- | ---: | ---: | --- |
| 401, random group kick | 337 | 2.9486915500841335 | Strict, numerical audit |
| 401, adjacent group kick | 508 | 2.9486927369055542 | Strict, starting file |
| 402, ordinary grid annealing | 7,284 | 2.9485287811255088 | Overlapping, within polygon cap |
| 402, grid annealing with contact-pair translations | 6,038 | 2.9485289799533745 | Overlapping, starting file |

Both kick methods used two or three shapes per move. Random selection improved
on the strict seed by 0.0000011868214207. The winner retained positive clearance
of 0.0000013658821949. Each method produced one graph among the strict files at
radius at most 2.9495, including the start. Random kicks reached that range 127
times and adjacent kicks 125 times. A directed trial with negative clearance was
excluded. The directed method's higher throughput gave no verified advantage
on this seed.

The lattice searches started from the round-3 annealed file and shared a cap of
0.996e-6 on each polygon intersection. Ordinary annealing improved by
0.0000001988278657. Of 3,048 proposed contact-pair translations, 77 were accepted.
The variant that proposed them half the time finished with the starting file.
Each method received 120 seconds. Across the seven ledger entries, measured
process wall times sum to 588.86 seconds and reported CPU times sum to 611.29
seconds. These totals exclude development, tests and separate post-run verification.

## Result and follow-up

The independent audit of the lowest-radius file finds geometric overlap. Its
largest official polygon intersection is 9.956212724101576e-7. In a fresh
environment from the lockfile, the pinned validator reproduced its radius
and that of the strict file. The new score lies 0.0000018572398974 above the
first-place server score. At 11:46:32 UTC on December 11 the public API still
listed the leader at 2.9485269238856113, rank 14 at 2.9485289349120842, and our
submitted file at rank 15 of 49. The tournament credential was unavailable.
The competition rank therefore remains attached to the round-2 submission.
See [candidate provenance](../solutions/SOURCES.md) for hashes and source files.

The priority follow-up is a paired comparison on the independently recovered
seed-44 structure and our original structure using the same longer tolerance
polish, several grid annealing seeds, and a common polygon-area cap. This
tests whether the structure retained in A can convert its strict packing
advantage observed in earlier work into a competitive rounded score. Replicate
ordinary grid annealing before drawing a general conclusion about coordinated moves.

## Reproduction

The A replay instructions above use the saved shortlist. For B and C, run the
following in a fresh working copy whose corresponding r4b and r4c output
directories do not yet exist. The scripts create their own manifests.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
.venv/bin/python experiments/r4_topology.py random
.venv/bin/python experiments/r4_topology.py directed
.venv/bin/python experiments/r4_grid.py
.venv/bin/semipack validate solutions/round4_strict.json
.venv/bin/semipack validate solutions/round4_official.json
```
