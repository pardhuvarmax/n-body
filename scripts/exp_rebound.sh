#!/usr/bin/env bash
# Head-to-head with REBOUND (same ICs): generate ICs with the C++ code, time REBOUND, time ours single-thread and 24-thread.
set -euo pipefail; cd "$(dirname "$0")/.."
X=./build/nbody; O=output/exp; mkdir -p $O
for n in 2000 4000 8000 16000; do $X run --n $n --steps 0 --out data/exp/ic_$n --out_every 1 --diag_every 1 --impl seq >/dev/null; done
.venv/bin/python scripts/rebound_timing.py 2000,4000,8000,16000
$X bhscale --ns 2000,4000,8000,16000 --threads 1,24 --theta 0.5 --quad 0 --reps 9 --out $O/ours_bh_vs_rebound.csv >/dev/null
$X bhtest --ns 16000 --thetas 0.3,0.5,0.7,1.0 --quads 0 --threads 1 --reps 3 --out $O/ours_bh_1thread_n16000.csv >/dev/null
