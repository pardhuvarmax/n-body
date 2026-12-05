# N-body galaxy-encounter experiment

A small, *scientifically honest* direct N-body experiment: two disk-galaxy-like particle systems on a
parabolic encounter, integrated with a softened-Newtonian O(N²) solver (C++20, OpenMP). Visualisation is
delegated to ParaView (VTP files + a `pvbatch` script). This is a **simplified collisionless gravitational
toy model** – no gas, no dark-matter halo, no star formation/evolution, no cosmology.

## Build & run
```
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER=/usr/bin/g++   # see note below
cmake --build build
./scripts/validate.sh                                  # Kepler + timestep + isolated disk (~1 min)
./build/nbody run --config configs/default.cfg         # N=4000, T=60, 121 VTP frames (~30 s)
./build/nbody bench --ns 500,1000,2000,4000,8000,16000 --threads 2,4,8,12,16,24 --steps 20 --reps 5
python3 -m venv .venv && .venv/bin/pip install numpy matplotlib && .venv/bin/python scripts/analyze.py
pvbatch visualization/render.py presentation           # needs ParaView (not yet run)
```
Note: on this machine the default `c++` is a Nix compiler without OpenMP, hence the explicit g++.
Any `key = value` in a config can be overridden as `--key value`. `n>100000` is refused without `--force 1`.

## Model
Units G = 1; galaxy 1 has M = 1 and disk scale length R_d = 1 (galaxy 2: mass 0.6, lengths scaled by √0.6).
* **Force**: Plummer-softened, a_i = G Σ_j m_j (r_j − r_i)/(|r_j − r_i|² + ε²)^{3/2}, ε = 0.05. Potential
  energy uses the matching softened form, so E = K + W is the exact conserved quantity of the discretised physics.
* **Integrator**: kick-drift-kick leapfrog (symplectic, 2nd order, time-reversible), fixed dt = 0.005.
* **Galaxy**: one heavy central "bulge" point (30 % of mass) + exponential disk (R ≤ 4 R_d, sech² vertical
  profile, h_z = 0.05) of equal-mass particles. Rotation speed from the *spherically approximated*
  enclosed mass in the softened potential, plus Gaussian dispersion σ = 0.2 v_c per component.
  Disks are tilted (30°, −60° / 45°) so the encounter is 3-D.
* **Orbit**: parabolic (E = 0) relative orbit, pericentre r_p = 3, start separation 14, COM frame
  (net momentum removed exactly). Seeded `mt19937_64` (seed 12345).

## Results actually measured (this machine, see `output/`)
**Kepler two-body (e = 0.6, ε = 0, 10 orbits)** – `kepler_convergence.csv`: max |ΔE/E| falls 4.0× per dt halving
(0.0999 → 1.1e-4 from 50 to 1600 steps/orbit), position error after 10 orbits likewise 1.44 → 1.6e-3: clean
2nd-order convergence; |ΔL/L| ≈ 1e-15 (round-off).

**Timestep sensitivity (merger IC, N = 1000, T = 20)** – `timestep_sensitivity.csv`: max |ΔE/E₀| =
8.1e-3, 5.6e-4, 1.4e-4, 4.3e-5, 1.2e-5 for dt = 0.02 … 0.00125. dt = 0.005 is used for production.
(The ratio is not exactly 4 because close encounters with the central points make the error non-smooth.)

**Isolated disk (N = 1000, T = 30)**: max |ΔE/E₀| = 1.1e-4, |ΔL/L| = 2.5e-15, |p| = 3e-16.

**Main run (N = 4000, T = 60, 12 000 steps)** – `data/merger_n4000/diagnostics.csv`: |ΔE/E₀| ≤ 4.5e-5
throughout (−2.7e-5 final), |p| ≤ 2e-15, centres first reach pericentre ≈ 2.6 at t ≈ 25. 30.9 s wall with 16 threads,
2.5 ms/step, peak RSS 4.9 MB. Sequential and OpenMP results are bit-identical on all benchmark cases
(max position difference 0) because each particle's force is always summed in the same order.

**Scaling** – see the *Extended study* section below (the first-round numbers were measured with short, cold runs on a
low-power profile and are superseded).

## Extensions (second round)

**Live dark-matter halo + prograde encounter** (`configs/halo_n20000.cfg`): each galaxy = bulge point (10 %) +
exponential disk (40 %) + truncated Plummer halo (50 %, a = 3 R_d) of equal-mass particles; disk speeds use the total
enclosed mass, halo particles get an isotropic Jeans-equation dispersion; disks are colder (σ = 0.1 v_c). N = 20 000
(~8.9 k disk particles), M2/M1 = 0.8, r_p = 4. An isolated halo+disk test (N = 8000, T = 40, direct) conserves energy
to 4e-6 but is **not an exact equilibrium**: halo r50 grew 3.3 → 3.8 and disk r90 3.0 → 5.0 (heating); see `scripts/structure.py`.

**Barnes-Hut** (`src/bh.cpp`, `--impl bh --theta 0.5`): monopole octree, serial build, OpenMP traversal.
`nbody bhtest` (`output/barneshut.csv`) compares it with direct OpenMP summation; current numbers (24 threads, monopole and quadrupole) are in the *Extended study* below.

Break-even is around N ≈ 10⁴ for ~1 % force error; below that direct summation wins. **BH is not energy/momentum-conserving**:
the N = 20 000 production run (`data/merger_n20000`, 12 000 steps, 247 s wall, 19.7 ms/step, 241 frames) drifts
ΔE/|E0| = 2.4e-3 and |p| = 2.3e-3 by T = 60 (direct runs: ≤ 5e-5 and ~1e-15), because tree forces are not pairwise
antisymmetric. Use direct summation when conservation matters; use BH for the large demonstration run.

**REBOUND 5.2.3 cross-check** (`scripts/rebound_check.sh` → `output/rebound_check.txt`; N = 500, same ICs, softening 0.05):
* C++ direct forces vs REBOUND direct: rms relative difference 1.3e-7 (floor set by the 9-digit ASCII positions handed to REBOUND).
* C++ BH (θ = 0.5) vs REBOUND direct: rms 7.3e-3; REBOUND's own tree at θ = 0.5: rms 6.2e-3 (comparable, as expected).
* Positions at T = 3: C++ leapfrog (dt = 5e-4) vs REBOUND IAS15: rms 3.5e-6, max 3.4e-5 (mean |r| = 7.7);
  energy drift C++ −2.1e-8 vs IAS15 1.5e-16. Consistent with 2nd-order leapfrog error.
This is a short-time check; N-body trajectories diverge chaotically over long times, so it does not validate T = 60 trajectories.

## Visualisation (ParaView 6.2.1, `pvbatch`, offscreen)
`pvbatch visualization/render.py <scientific|presentation> [series.pvd] [outdir] [first:last:step]` renders
3840×2160 frames from `series.pvd` using only ParaView filters/representations/camera/SaveScreenshot:
* **scientific**: fixed camera, axes + colour bar; bulge+disk coloured by galaxy of origin, halo faint.
* **presentation**: orbiting camera, disk particles coloured by speed (fixed range 0.2–2), **trails** from ParaView's
  `TemporalParticlesToPathlines` (last 9 saved positions of every 3rd disk particle, i.e. derived from the actual saved
  history), faint halo, time label.
Outputs (241 frames, 30 fps): `output/galaxy_{scientific,presentation}_4k.mp4` (H.264); PNG frames in `output/render_*/`.
Playing the H.264 MP4s in VLC on Arch needs `vlc-plugin-ffmpeg`. Interactive: `paraview data/merger_n20000/series.pvd`.

## Status / remaining limitations
* Disk/halo ICs are approximate (spherical-enclosed-mass approximation, truncated halo), not equilibrium models.
* GPU: the laptop has no NVIDIA stack; a CUDA direct-summation kernel was run on a free Google Colab T4 instead (`gpu/`, a different machine; results in `output/exp/gpu_t4_colab.csv`).
* Barnes-Hut is monopole-only with a serial tree build (limits scaling at small N).

Files: `src/` (solver, `bh.cpp`, ICs, VTP writer); `include/nbody.hpp`; `configs/`; `scripts/` (validate, analyze, rebound_check, structure);
`visualization/render.py`; `data/` (generated); `output/` (CSV, PNG, videos).

## Extended study (paper: `docs/paper/nbody.pdf`, 21 pages)
Title: *Accuracy and Parallel Scaling of Direct and Barnes–Hut N-Body Solvers: A Validated Case Study on a Two-Galaxy Encounter*.
All numbers are measured (`output/exp/`); power profile `performance` unless stated (`output/exp/quiet/` = same suite under `quiet`;
`output/exp/prewalk/` = Barnes–Hut results before the tree-order walk).

* **Solvers**: Barnes–Hut quadrupole (`--quad 1`); **tree-order target walk** (default; bitwise-identical forces, traversal up to
  5.4× faster at N = 10⁶); optional **parallel tree build** (`--par_build 1 --build_depth 4`, forces identical to 5e-16, ~2.8× faster
  build, pays above N ≈ 3·10⁴); direct-kernel AoS/SoA/float/mixed study with FMA peaks and roofline (`nbody kernels`);
  single-precision full-encounter test (`nbody precision`); block timesteps (`nbody block`); exact-DF Plummer/Hernquist spheres
  (`--scenario plummer --model 0|1|2`); Eddington halo (`--halo_model 1`); BH to N = 4·10⁶.
* **Hybrid cores**: E-core 4.1× slower than a P-core; 24 threads = 9.2 of 11.9 P-core equivalents (77 %; 94 % under `quiet`).
* **Barnes–Hut** (N = 2.56·10⁵, θ = 0.5, 24 thr): monopole 40× faster than direct (1.1 % rms force error), quadrupole 32× (0.18 %);
  quadrupole θ = 0.5 beats monopole θ = 0.3 in both time and error. N = 10⁶: 515 ms/eval (was 1.2 s); serial build 42 % of the time;
  strong scaling at N = 2.56·10⁵: 6.8× (9.6× with the parallel build). Our 1-thread tree is 1.6–2.2× faster than REBOUND's.
* **Single precision**: energy error unchanged (6e-5 → 8e-5 over T = 60), momentum drift 2e-6 vs 2e-15, trajectories decorrelate at t ≈ 13–16.
* **GPU (Colab T4, separate machine)**: FP32 135–180 Gpair/s (7–9× laptop CPU FP64); FP64 3.4–4.3 Gpair/s (3–6× slower).
* **Block timesteps**: ≤ 1.3× fewer pair interactions at equal energy error; negative result.
* **Physics** (3 realisations where stated): dynamical friction vs Chandrasekhar (lnΛ 2.0–2.25); relaxation rate ∝ N^−0.93;
  exact-DF spheres stable, Jeans-sampled ones drift; Eddington halo does *not* stabilise the galaxy (disk set-up dominates);
  30-run merger sweep; resolution study (3 realisations per N).
* **Chaos**: the same seed gave different merger outcomes from two code builds; results are bit-reproducible per binary only.
* **Reproduce**: `scripts/exp_perf.sh`, `exp_perf2.sh`, `exp_perf3.sh` (idle machine), `exp_rebound.sh`, `exp_block.sh`,
  `exp_physics.sh [mode] [seeds]`, `gpu/colab_bench.py` via `colab run`, `exp_analyze.py`, `exp_figures.py`, `latexmk -pdf docs/paper/nbody.tex`.
* **Remaining caveats**: the disk–halo galaxy model is still not an exact
  equilibrium; no GPU tree code and the GPU is a different machine; no MPI; references were checked against ADS/Crossref/publisher pages.

## License and citation
MIT (see `LICENSE`) for the code, data and manuscript. Cite with `CITATION.cff` (GitHub's "Cite this repository"); each GitHub release is archived on Zenodo: [10.5281/zenodo.24866500](https://doi.org/10.5281/zenodo.24866500) (all versions; v1.0.0 is [10.5281/zenodo.24866501](https://doi.org/10.5281/zenodo.24866501)).

**Cite as** (version v1.0.0):

> Konduru, P. S. R. V. (2026). *n-body: direct and Barnes-Hut N-body solvers, with a study of accuracy and parallel scaling* (Version v1.0.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.24866501
