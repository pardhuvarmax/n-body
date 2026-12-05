# output/
* `benchmark.csv`, `benchmark.png` – serial vs OpenMP scaling (N = 500…16000, 2…24 threads).
* `barneshut.csv` – Barnes-Hut speed/accuracy vs θ and N.
* `kepler_convergence.csv`, `timestep_sensitivity.csv`, `validation.png`, `run_conservation.png` – validation.
* `rebound_check.txt` – REBOUND cross-check log.
* `galaxy_scientific_4k.mp4`, `galaxy_presentation_4k.mp4` – 3840×2160, 241 frames @ 30 fps, rendered by ParaView.
* `render_*/` – PNG frames (git-ignored; regenerate with `visualization/render.py`).
Benchmarks were measured on a shared, hybrid P/E-core machine; see the top-level README caveats.
* `exp/` – extended-study results: `pin_*.csv`, `per_core.csv`, `bh_*.csv`, `rebound_timing.csv`, `bh_buildscale_*.csv`, `bh_big_*.csv`, `kernels_*.csv`, `blockstep.csv`, `resolution.csv`, `drift_vs_theta.csv`, `relaxation.csv`, `dynfric.csv`, `merger_sweep.csv`, `environment.txt` (machine state, power profile).
* `exp/quiet/` – the same performance suite under the laptop's low-power (`quiet`) profile; `exp/unaligned/` – earlier benchmark before warm-up/aligned arrays (kept as evidence of the timing variation).
