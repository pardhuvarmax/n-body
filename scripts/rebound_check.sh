#!/usr/bin/env bash
set -euo pipefail; cd "$(dirname "$0")/.."
C="--config configs/halo_n20000.cfg --n 500 --out data/rebound_check --out_every 6000 --diag_every 6000"
./build/nbody run $C --impl seq --steps 0 --dump_accel data/rebound_check/accel_seq.csv >/dev/null
./build/nbody run $C --impl bh --theta 0.5 --steps 0 --dump_accel data/rebound_check/accel_bh.csv >/dev/null
./build/nbody run $C --impl seq --steps 6000 --dt 0.0005 | tail -1   # T=3
.venv/bin/python scripts/rebound_check.py | tee output/rebound_check.txt
