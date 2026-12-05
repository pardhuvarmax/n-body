# src/
* `main.cpp` – CLI (`run`, `kepler`, `bench`, `bhtest`, `bhscale`, `bhcheck`, `block`, `kernels`; scenarios `merger|isolated|plummer|satellite`), config parsing (`--config f.cfg`, `--key value` overrides), diagnostics CSV, timing.
* `solver.cpp` – direct O(N²) force kernels (serial/OpenMP, shared non-inlined inner loop), KDK leapfrog, diagnostics.
* `bh.cpp` – Barnes-Hut octree (monopole, optional quadrupole) with OpenMP traversal and a build/traverse time breakdown.
* `ic.cpp` – initial conditions: disk + bulge + optional Plummer halo galaxies, parabolic encounter, Kepler orbit, isotropic Plummer sphere with optional heavy satellite.
* `kernels.cpp` – direct-kernel layout/precision variants and machine peaks (FMA, triad).
* `io.cpp` – ASCII VTP (ParaView PolyData) writer and `.pvd` time-series index.
Headers: `../include/nbody.hpp`.
