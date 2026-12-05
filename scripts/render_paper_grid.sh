#!/usr/bin/env bash
# ParaView frames for the paper's snapshot grid (6 times x 2 views, 1600x720 each). Needs data/merger_n20000 (configs/halo_n20000.cfg).
set -euo pipefail; cd "$(dirname "$0")/.."
mkdir -p data/exp/paperviz
for spec in "90 17" "110 17" "130 18" "150 18" "180 23" "240 29"; do
  set -- $spec
  for m in scientific presentation; do
    KB_RES=1600x720 pvbatch visualization/render_paper.py $m $1 data/exp/paperviz/grid_${m}_$1.png $2 6 2>&1 | grep -E "wrote|Error" || true
  done
done
# the two large 2560x1440 renders at t = 37.5 (also used in docs/images/paraview)
for m in scientific presentation; do
  d=$([ $m = scientific ] && echo 20 || echo 18)
  pvbatch visualization/render_paper.py $m 150 data/exp/paperviz/$([ $m = scientific ] && echo sci || echo pres)_150.png $d 7 2>&1 | grep -E "wrote|Error" || true
done
