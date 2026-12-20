# Manuscript

[Read the compiled paper](main.pdf). The geometric lower bound appears
in [annulus.tex](annulus.tex) and [occupancy.tex](occupancy.tex). [joint.tex](joint.tex) and
[latest.tex](latest.tex) describe contact optimization, numerical
results and replay commands through round 11. [Round 12](round12.tex) gives the latest competition result, server calibration and the two geometric certificates. The bibliography is inline.

From the puzzle directory, run the following in an environment with
pdfLaTeX, standard LaTeX packages and the repository dependencies.

```bash
python3 -I experiments/r12_bound_check.py
python3 -I experiments/r12_certificate.py
.venv/bin/python experiments/verify_final.py
cd paper
pdflatex -halt-on-error main.tex
pdflatex -halt-on-error main.tex
```

The final verifier refreshes the two latest figures and the JSON check
record. Earlier figures remain as the original historical exhibits.
