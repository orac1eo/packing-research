# Manuscript

[Read the compiled paper](main.pdf). The geometric lower bound appears
in [radial.tex](radial.tex) with the previous arguments in [annulus.tex](annulus.tex) and [occupancy.tex](occupancy.tex). [joint.tex](joint.tex) and
[latest.tex](latest.tex) describe contact optimization, numerical
results and replay commands through round 11. [Round 12](round12.tex) gives the round 12 competition result, server calibration and the two geometric certificates. The [stress analysis](stress.tex) motivates the [integer search](round14.tex). The [translation and support analysis](round15.tex) covers rounds 15 and 16. [Round 17](r17bound.tex) strengthens the radial certificate and its polygon transfer.
The [three-step proof](r17support.tex) and [quadratic search](r17modes.tex)
cover the local grid. [Round 18](../experiments/round18_report.md) tests
second choices at fixed orientations. The [angle correction](r19.tex)
and [extended center search](r20.tex) cover rounds 19 and 20.
[Competing supports and integrality](r21.tex) covers rounds 21 and 22.
[Block projections and geometric checks](r23.tex) covers rounds 23 and 24.
[Relative motion and flat contacts](r25.tex) covers rounds 25 and 26.
[Complete wall screening](r27.tex) covers rounds 27 and 28.
[Local obstruction and integer ranking](r29.tex) covers rounds 29 and 30.
[Area sensitivity and signed angles](r31.tex) covers rounds 31 and 32.
[Opposed diameters and translation bounds](r33.tex) covers rounds 33 and 34.
[Partial reflection and strict certificates](r35.tex) covers rounds 35 and 36.
[Matched cores and quadratic contact cuts](r37.tex) covers rounds 37 and 38.
[Reproduction commands](../experiments/r38/README.md) include both branch controls.
[Round 39](r39.tex) releases the core coordinates and tests several
assignments at the same orientation. See the [replay instructions](../experiments/r39/README.md).
[Round 40](r40.tex) derives the conditional shell volume and proves
the two best printed grids have identical geometric radii. The
[reproduction guide](../experiments/r40/README.md) includes a stand-alone rational check.
[Round 41](r41.tex) proves a seven-step relative exclusion and
[round 42](r42.tex) identifies the two-row conflict after releasing
the centers. See the [integer verifier](../experiments/r41a/README.md),
[fixed-center certificates](../experiments/r42/README.md) and
[pose domains](../experiments/r42b/README.md) for reproduction.
[Round 43](r43.tex) covers single partial reflections and the projected
simplex search. See the [proof replay](../experiments/r43b/README.md)
and [numerical replay](../experiments/r43/README.md).
Run `python3 -I experiments/r36/graph_certificate.py` from the puzzle root to verify the new upper bound and noncongruence.
The bibliography is inline.

From the puzzle directory, run the following in an environment with
pdfLaTeX, standard LaTeX packages and the repository dependencies.

```bash
mkdir -p .cache
c++ -O3 -std=c++17 experiments/r17a/replay.cpp -o .cache/r17integer
.cache/r17integer experiments/runs/r17a_bound/2.834_210a.txt
PYTHONPATH=experiments .venv/bin/python experiments/r17c/check.py 3
python3 -I experiments/r13b/verify.py
.venv/bin/python experiments/r13a/figure.py
python3 -I experiments/r12_certificate.py
python3 experiments/r15_support.py
.venv/bin/python experiments/r16_verify.py --rebuild-pairs
.venv/bin/python experiments/verify_final.py
cd paper
pdflatex -halt-on-error main.tex
pdflatex -halt-on-error main.tex
```

The final verifier refreshes the round 15 figure and the JSON check
record. Earlier figures remain as the original historical exhibits.
