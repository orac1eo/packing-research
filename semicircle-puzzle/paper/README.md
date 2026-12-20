# Manuscript

[Read the compiled paper](main.pdf). The geometric lower bound appears
in [radial.tex](radial.tex) with the previous arguments in [annulus.tex](annulus.tex) and [occupancy.tex](occupancy.tex). [joint.tex](joint.tex) and
[latest.tex](latest.tex) describe contact optimization, numerical
results and replay commands through round 11. [Round 12](round12.tex) gives the round 12 competition result, server calibration and the two geometric certificates. The [stress analysis](stress.tex) motivates the [integer search](round14.tex). The [translation and support analysis](round15.tex) covers rounds 15 and 16. The bibliography is inline.

From the puzzle directory, run the following in an environment with
pdfLaTeX, standard LaTeX packages and the repository dependencies.

```bash
mkdir -p .cache
c++ -O3 -std=c++17 -DINTEGER_ONLY experiments/r13a/check.cpp -o .cache/r13integer
.cache/r13integer experiments/runs/r13a_radial/tangent_2833000_160.txt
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
