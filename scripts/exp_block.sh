#!/usr/bin/env bash
# Individual (block) timesteps vs a fixed global step, direct summation, N=4000 encounter, T=60 -> output/exp/blockstep.csv
set -euo pipefail; cd "$(dirname "$0")/.."
X=./build/nbody; O=output/exp/blockstep.csv; rm -f $O
C="--config configs/default.cfg --n 4000 --T 60 --threads 24 --out $O"
$X block $C --levels 0 --dt_max 0.02    > /dev/null   # fixed, coarse
$X block $C --levels 0 --dt_max 0.005   > /dev/null   # fixed, production
$X block $C --levels 0 --dt_max 0.00125 > /dev/null   # fixed, finest step used by the block runs
$X block $C --levels 4 --dt_max 0.02  --eta 0.1  > /dev/null
$X block $C --levels 5 --dt_max 0.04  --eta 0.1  > /dev/null
$X block $C --levels 5 --dt_max 0.04  --eta 0.05 > /dev/null
$X block $C --levels 6 --dt_max 0.04  --eta 0.025 > /dev/null
