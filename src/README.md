# src/
* `main.cpp` – CLI (`run`, `kepler`, `bench`, `bhtest`), config parsing (`--config f.cfg`, `--key value` overrides), diagnostics CSV, timing.
* `solver.cpp` – direct O(N²) force kernels (serial/OpenMP, shared non-inlined inner loop), KDK leapfrog, diagnostics.
* `bh.cpp` – Barnes-Hut octree (monopole) with OpenMP traversal.
* `ic.cpp` – initial conditions: disk + bulge + optional Plummer halo galaxies, parabolic encounter, Kepler orbit.
* `io.cpp` – ASCII VTP (ParaView PolyData) writer and `.pvd` time-series index.
Headers: `../include/nbody.hpp`.
