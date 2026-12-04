#!/usr/bin/env bash
# Scientific validation: Kepler convergence, timestep sensitivity (merger IC), isolated-disk stability.
set -euo pipefail
cd "$(dirname "$0")/.."
B=./build/nbody; mkdir -p output data/validation
echo "== 1. Kepler two-body (e=0.6, eps=0): convergence in dt"
$B kepler --out output/kepler_convergence.csv
echo "== 2. Timestep sensitivity: merger IC, N=1000, T=20"
echo "dt,steps,max_abs_dE_rel,final_dE_rel,max_pmag,max_abs_dL_rel" > output/timestep_sensitivity.csv
for dt in 0.02 0.01 0.005 0.0025 0.00125; do
  steps=$(python3 -c "print(round(20/$dt))")
  $B run --n 1000 --dt $dt --steps $steps --out_every $steps --diag_every $((steps/100)) --out data/validation/dt_$dt >/dev/null
  awk -F, -v dt=$dt -v st=$steps 'NR>1{e=($6<0?-$6:$6); if(e>me)me=e; if($10>mp)mp=$10; l=($14<0?-$14:$14); if(l>ml)ml=l; fe=$6} END{printf "%s,%s,%.4e,%.4e,%.3e,%.4e\n",dt,st,me,fe,mp,ml}' data/validation/dt_$dt/diagnostics.csv | tee -a output/timestep_sensitivity.csv
done
echo "== 3. Isolated disk N=1000, T=30 (energy/momentum/L)"
$B run --scenario isolated --n 1000 --dt 0.005 --steps 6000 --out_every 1000 --diag_every 100 --out data/validation/isolated >/dev/null
awk -F, 'NR>1{e=($6<0?-$6:$6); if(e>me)me=e; if($10>mp)mp=$10; l=($14<0?-$14:$14); if(l>ml)ml=l} END{printf "isolated: max|dE/E0|=%.3e max|p|=%.3e max|dL/L0|=%.3e\n",me,mp,ml}' data/validation/isolated/diagnostics.csv
