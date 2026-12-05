# docs/
* `methodology.md` – assumptions, equations, validation list and limitations.
* `report/nbody.tex`, `report/nbody.pdf` – 19-page LaTeX paper (single column, justified, no frames): methods, setup, validation, performance (hybrid cores, Pareto, REBOUND), physics experiments, discussion, derivations and reproducibility appendices. (the earlier 5-page report is in the git history).
  Rebuild: `.venv/bin/python scripts/report_figures.py && (cd docs/report && latexmk -pdf nbody.tex)`.
  `report/figures/` and `report/tab_*.tex` are generated from the recorded CSVs by `scripts/report_figures.py`.
  Section sources: `report/sec_drift.tex`, `report/sec_physics.tex`, `report/sec_resolution.tex`, `report/appendix.tex`, `report/refs.tex` (references verified against ADS/Crossref/publisher pages).
