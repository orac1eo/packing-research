# Paper

`main.tex` is an arXiv-style manuscript; `numbers.tex` holds the result macros and
`figures/` the figures built by `experiments/make_figures.py`.

No TeX engine was installed on the machine that produced the manuscript (no `pdflatex`,
`xelatex`, `lualatex`, `tectonic` or `latexmk`), so no PDF was built.  With a TeX
installation the manuscript compiles with

    pdflatex main.tex

from this directory (the bibliography is inline).
