# Manuscript

[Read the compiled paper](main.pdf). The geometric lower bound appears
in [annulus.tex](annulus.tex). [joint.tex](joint.tex) and
[latest.tex](latest.tex) describe contact optimization, numerical
results and replay commands. The bibliography is inline.

From the puzzle directory, run the following in an environment with
pdfLaTeX, standard LaTeX packages and the repository dependencies.

```bash
.venv/bin/python experiments/verify_final.py
cd paper
pdflatex -halt-on-error main.tex
pdflatex -halt-on-error main.tex
```

The final verifier refreshes the two latest figures and the JSON check
record. Earlier figures remain as the original historical exhibits.
