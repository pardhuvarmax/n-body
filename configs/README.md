# configs/
`key = value` files for `nbody run --config <file>`; any key can be overridden with `--key value`.
* `default.cfg` – baseline: N = 4000, no halo, direct OpenMP, T = 60 → `data/merger_n4000`.
* `halo_n20000.cfg` – improved: N = 20000, live halos, prograde, Barnes-Hut → `data/merger_n20000`.

Keys: `scenario` (merger|isolated), `n`, `seed`, `mass_ratio`, `bulge_frac`, `halo_frac`, `halo_a`, `rd`, `rmax`, `zd`,
`sigma_frac`, `rp`, `d0`, `incl1/2`, `omega1/2` (deg), `eps`, `dt`, `steps`, `out_every`, `diag_every`,
`impl` (seq|omp|bh), `theta`, `threads`, `out`, `dump_accel`, `force`.
