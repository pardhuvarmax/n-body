# scripts/
* `validate.sh` – Kepler convergence, timestep sensitivity, isolated disk → `output/*.csv`.
* `analyze.py` – benchmark/validation/conservation plots (needs numpy + matplotlib; `.venv`).
* `rebound_check.sh` / `rebound_check.py` – cross-check forces and T = 3 trajectories against REBOUND (`pip install rebound` in `.venv`) → `output/rebound_check.txt`.
* `structure.py` – Lagrange radii of disk/halo in first/last frame of a run directory.
Run from the repo root after building (`cmake -S . -B build -DCMAKE_CXX_COMPILER=/usr/bin/g++ && cmake --build build`).
* `report_figures.py` – light-style figures and LaTeX tables for `docs/report` from the recorded CSVs and frames.
