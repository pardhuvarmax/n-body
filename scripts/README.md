# scripts/
* `validate.sh` – Kepler convergence, timestep sensitivity, isolated disk → `output/*.csv`.
* `analyze.py` – benchmark/validation/conservation plots (needs numpy + matplotlib; `.venv`).
* `rebound_check.sh` / `rebound_check.py` – cross-check forces and T = 3 trajectories against REBOUND (`pip install rebound` in `.venv`) → `output/rebound_check.txt`.
* `structure.py` – Lagrange radii of disk/halo in first/last frame of a run directory.
Run from the repo root after building (`cmake -S . -B build -DCMAKE_CXX_COMPILER=/usr/bin/g++ && cmake --build build`).
* `report_figures.py` – light-style figures and LaTeX tables for `docs/paper` from the recorded CSVs and frames.
* `exp_perf.sh` – all performance experiments (direct benchmark, P/E-core pinning, per-core speed, Barnes–Hut Pareto, build/traverse breakdown, strong/weak scaling) → `output/benchmark.csv`, `output/barneshut.csv`, `output/exp/`. Needs an idle machine.
* `exp_rebound.sh`, `rebound_timing.py` – head-to-head timing and force accuracy vs REBOUND on identical ICs.
* `exp_physics.sh [drift|relax|df|sweep|single|resolution|all] [seeds]` – energy drift vs θ, two-body relaxation vs N, dynamical friction, 3-seed merger sweep, resolution study (raw runs → `data/exp`, git-ignored).
* `exp_analyze.py` – analysis of the physics runs → `output/exp/*.csv`, `docs/paper/figures/`.
* `exp_figures.py` – performance figures and LaTeX tables for the report.
* `exp_perf2.sh` – parallel tree build vs threads, scaling to 4·10⁶ particles, kernel layout/precision + FMA/triad peaks (idle machine).
* `exp_block.sh` – individual (block) timesteps vs fixed global step.
* `exp_perf3.sh` – Barnes–Hut suite re-run with the tree-order walk (before-results kept in `output/exp/prewalk/`).
* `viz_figures.py` – matplotlib visualisation figures (merger-sweep final states, resolution study) for the paper.
* `render_paper_grid.sh` – the 12 ParaView frames (6 times x 2 views) for the paper's snapshot grid; `viz_figures.py` assembles them.
* `make_cover.sh` – rebuilds the 900x1200 cover image in `docs/images/cover/` with ImageMagick.
