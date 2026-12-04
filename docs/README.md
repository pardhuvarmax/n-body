# docs/
* `methodology.md` – assumptions, equations, validation list and limitations.
* `report/report.tex`, `report/report.pdf` – 5-page LaTeX report (single column, justified, no frames) with equations, validation, scaling, Barnes–Hut and REBOUND results.
  Rebuild: `.venv/bin/python scripts/report_figures.py && (cd docs/report && latexmk -pdf report.tex)`.
  `report/figures/` and `report/tab_*.tex` are generated from the recorded CSVs by `scripts/report_figures.py`.
