# docs/
* `methodology.md` – assumptions, equations, validation list and limitations.
* `paper/nbody.tex`, `paper/nbody.pdf` – 19-page LaTeX paper (single column, justified, no frames): methods, setup, validation, performance (hybrid cores, Pareto, REBOUND), physics experiments, discussion, derivations and reproducibility appendices. (the earlier 5-page report is in the git history).
  Rebuild: `.venv/bin/python scripts/report_figures.py && (cd docs/paper && latexmk -pdf nbody.tex)`.
  `paper/figures/` and `paper/tab_*.tex` are generated from the recorded CSVs by `scripts/report_figures.py`.
  Section sources: `paper/sec_drift.tex`, `paper/sec_physics.tex`, `paper/sec_resolution.tex`, `paper/appendix.tex`, `paper/refs.tex` (references verified against ADS/Crossref/publisher pages).
* `images/` – ParaView screenshots and a cover image generated for the study (see its README).
