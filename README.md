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
* GPU: `nvidia-smi`/`nvcc` absent, so no CUDA work was attempted.
* Barnes-Hut is monopole-only with a serial tree build (limits scaling at small N).

Files: `src/` (solver, `bh.cpp`, ICs, VTP writer); `include/nbody.hpp`; `configs/`; `scripts/` (validate, analyze, rebound_check, structure);
`visualization/render.py`; `data/` (generated); `output/` (CSV, PNG, videos).

## Extended study (paper: `docs/report/nbody.pdf`, 19 pages)
Title: *Accuracy, Parallel Scaling and Physical Validation of Direct and Barnes–Hut N-Body Solvers*. All numbers below are
measured (`output/exp/`); power profile `performance` unless stated (`output/exp/quiet/` holds the same suite under `quiet`).

* **Solvers**: Barnes–Hut quadrupole (`--quad 1`), optional **parallel tree build** (`--par_build 1 --build_depth 4`,
  forces identical to the serial build to 5e-16; 2.8–3.3× faster build, helps at N ≈ 1e5, not at N ≥ 1e6), direct-kernel
  **AoS/SoA/float/mixed** study with measured FMA peaks and roofline (`nbody kernels`), **block timesteps** (`nbody block`),
  exact-DF Plummer/Hernquist spheres (`--scenario plummer --model 0|1|2`), BH to N = 4·10⁶.
* **Hybrid cores**: one E-core is 4.1× slower than a P-core; 24 threads reach 9.2 P-core equivalents of an 8P+16E ceiling
  of 11.9 (77 %; 94 % under `quiet`). Direct 24-thread speedup vs one serial thread: 8.9× at N = 16 000.
* **Barnes–Hut Pareto** (N = 2.56·10⁵, θ = 0.5): monopole 26.8× faster than direct, 1.1 % rms force error; quadrupole 22.9×,
  0.18 %; quadrupole θ = 0.5 beats monopole θ = 0.3 in both time and error. Serial build = 22 % of time at N = 10⁶.
* **Kernel**: SoA double 39.9 GFLOP/s (46 % of the P-core FP64 FMA peak); float 108.6 GFLOP/s (63 % of FP32 peak), force error 2e-6.
* **Block timesteps**: ≤ 1.3× fewer pair interactions at equal energy error, no gain at higher accuracy (error floor ~1e-3); a negative result.
* **Energy drift vs θ** (N = 4000, T = 60, 3 seeds): direct 5.8e-5; quadrupole θ = 0.3: 5.5e-5; monopole θ = 0.3: 9.1e-4.
* **REBOUND head-to-head** (same ICs, single thread): ours 2.4–2.6× faster direct, 1.1–1.4× faster tree.
* **Physics** (3 realisations per case unless noted): dynamical friction vs Chandrasekhar (fitted lnΛ = 2.0–2.25, rms 0.03 a);
  relaxation rate ∝ N^−0.93; exact-DF spheres stay in equilibrium while Jeans-sampled ones drift (r90 +12 %); 30-run merger sweep
  (prograde tails, retrograde compact, outcome scatter between realisations); resolution study N = 4000–64 000 (1 realisation each).
* **Chaos**: the same seed gave different merger outcomes (separation 4.5 vs 0.09 at T = 100) from two builds of the code that
  differ only in rounding: results are bit-reproducible per binary, not across builds.
* **Reproduce**: `scripts/exp_perf.sh`, `exp_perf2.sh` (idle machine), `exp_rebound.sh`, `exp_block.sh`, `exp_physics.sh [mode] [seeds]`,
  `exp_analyze.py`, `exp_figures.py`, then `latexmk -pdf docs/report/nbody.tex`.
* **Remaining caveats**: author, affiliation, ORCID and CRediT are filled in; the Zenodo DOI is a placeholder until a release is made; no GPU (no verified driver, and system
  settings are not changed by this project); the galaxy (disk+halo) model is still not an exact equilibrium (only single-component
  spheres have exact DFs here); the resolution study is one realisation per N. References were verified against ADS/Crossref/publisher
  pages (titles/pages/years); details such as chapter numbers should still be checked by the author before submission.
