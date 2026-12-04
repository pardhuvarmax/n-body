# Methodology and scientific assumptions

Simplified **collisionless gravitational toy model** of two disk galaxies. It is not a cosmological or
hydrodynamic simulation: no gas, star formation, stellar evolution or cosmology.

## Equations
Units G = 1 (galaxy 1: M = 1, disk scale length R_d = 1). Plummer-softened gravity:

    a_i = G Σ_{j≠i} m_j (r_j − r_i) / (|r_j − r_i|² + ε²)^{3/2},      W = −G Σ_{i<j} m_i m_j / √(r_ij² + ε²)

ε = 0.05. E = K + W is exactly conserved by the continuous softened dynamics, so energy drift measures integrator error.

## Integrator
Kick-drift-kick leapfrog (symplectic, 2nd order, time-reversible), fixed dt (0.005 production).
One force evaluation per step. Kepler test: error ∝ dt² (`output/kepler_convergence.csv`).

## Force solvers (`--impl`)
* `seq`  – direct O(N²), serial. Reference.
* `omp`  – same inner loop, OpenMP over targets (`schedule(dynamic,16)` because the CPU mixes P- and E-cores).
  Per-particle summation order is unchanged, so results are bit-identical to `seq`.
* `bh`   – Barnes-Hut octree, monopole, opening criterion size/d < θ; serial build, OpenMP traversal.
  Non-conservative (tree forces are not pairwise antisymmetric): energy/momentum drift ~1e-3 over T = 60.

## Initial conditions (`src/ic.cpp`)
Per galaxy: one central heavy point (bulge) + exponential disk (sech² vertical profile) + optional truncated
Plummer halo of equal-mass particles. Disk rotation speed: circular speed in the softened potential of the
*spherically approximated* enclosed mass (bulge + disk + halo), plus Gaussian dispersion σ = σ_frac·v_c per component.
Halo: isotropic Gaussian dispersion from the spherical Jeans equation. Galaxies are tilted, placed on a
parabolic (E = 0) relative orbit with pericentre r_p, and shifted to the exact centre-of-mass frame.
Seeded `std::mt19937_64` → reproducible on the same toolchain.

## Diagnostics recorded (`diagnostics.csv`)
Kinetic/potential/total energy, ΔE/|E0|, linear momentum, angular momentum (and ΔL/L0), centre of mass.

## Validation performed
1. Kepler two-body (e = 0.6, ε = 0): 2nd-order convergence; ΔL ~ 1e-15.
2. Timestep sensitivity on the merger IC (N = 1000).
3. Isolated disk / halo+disk stability checks.
4. Serial vs OpenMP: bit-identical.
5. REBOUND 5.2.3 (IAS15, direct and tree): forces, T = 3 trajectories (`output/rebound_check.txt`).
6. Barnes-Hut force error vs θ (`output/barneshut.csv`).

## Limitations
* Softening biases forces at r ≲ 2ε and suppresses close encounters.
* Finite N: relaxation and shot noise far exceed real galaxies; ~9k disk particles in the production run.
* ICs are approximate, not equilibrium models (spherical approximation; truncated halo; measured halo/disk expansion in isolation).
* Fixed global dt under-resolves orbits around the central point masses; N-body trajectories are chaotic, so
  energy conservation shows consistency, not trajectory accuracy over long times.
* Benchmarks ran on a hybrid P/E-core CPU while a VM used ~4 cores; timings are noisy (min of 5 reps).
* GPU (CUDA) not used: no working NVIDIA stack on the machine.

## Usage
See the top-level `README.md`. Config keys are listed in `configs/README.md`.
