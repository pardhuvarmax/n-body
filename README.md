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

**Scaling** – `benchmark.csv`, `benchmark.png`. Sequential: 0.97 / 3.8 / 15.2 / 60.7 / 196 ms per step at
N = 1k / 2k / 4k / 8k / 16k (≈ 1 G pair-interactions/s, scales ∝ N²). Best speedup: 8.3× at N = 4000 with
24 threads (efficiency 0.35), 9.5× at N = 8000. **Caveats**: (i) the CPU is hybrid (8 P-cores, 16 slower E-cores) so
efficiency per thread is inherently < 1 beyond 8 threads; (ii) a VirtualBox VM using ~4 cores was running the whole
time, so timings are noisy and non-monotonic in places (min of 5 reps reported); (iii) small N is overhead-dominated.

## Limitations (read before interpreting images)
* **Softening** suppresses close encounters below ε and biases the force at r ≲ 2ε; it is a numerical
  convenience, not physics.
* **Finite N / relaxation**: 4000 particles per system is far below a real galaxy; two-body relaxation and shot
  noise are much stronger than in reality. Disk particles are tracers of a smooth mass distribution only loosely.
* **No halo**: a self-gravitating disk without a halo is bar/spiral-unstable; the initial velocity field uses a
  spherical approximation. Initial conditions are not an equilibrium model.
* **Fixed global dt** under-resolves orbits near the central point masses; energy conservation (above) is the
  check that it is adequate, not a proof of trajectory accuracy (N-body trajectories are chaotic).
* Energy drift is *measured* from the code's own softened potential; it shows integrator consistency, not
  agreement with real galaxies. No independent reference code (e.g. REBOUND) has been run yet.

## Extensions (second round)

**Live dark-matter halo + prograde encounter** (`configs/halo_n20000.cfg`): each galaxy = bulge point (10 %) +
exponential disk (40 %) + truncated Plummer halo (50 %, a = 3 R_d) of equal-mass particles; disk speeds use the total
enclosed mass, halo particles get an isotropic Jeans-equation dispersion; disks are colder (σ = 0.1 v_c). N = 20 000
(~8.9 k disk particles), M2/M1 = 0.8, r_p = 4. An isolated halo+disk test (N = 8000, T = 40, direct) conserves energy
to 4e-6 but is **not an exact equilibrium**: halo r50 grew 3.3 → 3.8 and disk r90 3.0 → 5.0 (heating); see `scripts/structure.py`.

**Barnes-Hut** (`src/bh.cpp`, `--impl bh --theta 0.5`): monopole octree, serial build, OpenMP traversal.
`nbody bhtest` (`output/barneshut.csv`, 16 threads) vs direct OpenMP summation on the halo IC:

| N | θ | direct (ms) | BH (ms) | speedup | rms rel. force error |
|---|---|---|---|---|---|
| 4 000 | 0.5 | 3.8 | 3.3 | 1.1× | 7.2e-3 |
| 16 000 | 0.5 | 36.9 | 14.3 | 2.6× | 6.5e-3 |
| 64 000 | 0.5 | 457.6 | 65.1 | 7.0× | 6.8e-3 |
| 64 000 | 0.3 | 457.6 | 205.7 | 2.2× | 2.1e-3 |
| 64 000 | 1.0 | 457.6 | 20.9 | 21.9× | 3.9e-2 |

Break-even is around N ≈ 4000 (θ = 0.5); below that direct summation wins. **BH is not energy/momentum-conserving**:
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
