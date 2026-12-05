#!/usr/bin/env bash
# Physics experiments. Raw runs -> data/exp (git-ignored); summaries are made by scripts/exp_analyze.py.
#   drift  [seeds]: energy drift over a full run vs. opening angle (monopole / quadrupole); default seeds "12345 2 3"
#   relax         : two-body relaxation vs N (isolated Plummer sphere)
#   df     [seeds]: dynamical friction on a heavy satellite vs. Chandrasekhar
#   sweep  [seeds]: merger parameter sweep (spin orientation, mass ratio, pericentre), 10 runs per seed, 6 concurrent x 4 threads
#   single        : one sweep run alone on 24 threads (ensemble-vs-single-job comparison)
#   resolution [seeds] : the pro-pro q=1 merger at N = 4000 ... 64000 (default seed 12345 only)
set -euo pipefail; cd "$(dirname "$0")/.."
X=./build/nbody; D=data/exp; mkdir -p $D output/exp
what=${1:-all}; shift || true
tag() { [[ $1 == 12345 ]] && echo "" || echo "_s$1"; }

if [[ $what == all || $what == drift ]]; then
  for seed in ${@:-12345 2 3}; do t=$(tag $seed)
    $X run --config configs/default.cfg --seed $seed --impl omp --threads 24 --out_every 0 --out $D/drift_direct$t | tail -1
    for q in 0 1; do for th in 0.3 0.5 0.7 1.0; do
      $X run --config configs/default.cfg --seed $seed --impl bh --theta $th --quad $q --threads 24 --out_every 0 --out $D/drift_bh_q${q}_th$th$t | tail -1
    done; done
  done
fi

if [[ $what == all || $what == relax ]]; then
  for spec in "500 8" "1000 8" "2000 6" "4000 5" "8000 4" "16000 3" "32000 2"; do
    set -- $spec; n=$1; ns=$2
    for s in $(seq 1 $ns); do
      $X run --scenario plummer --n $n --seed $s --impl omp --threads 24 --eps 0.05 --dt 0.01 --steps 2000 --out_every 0 --diag_every 50 --out $D/relax_${n}_$s | tail -1
    done
  done
fi

if [[ $what == all || $what == df ]]; then
  MS=${MS:-0.005}; R0=${R0:-1.0}
  for seed in ${@:-12345 2 3}; do t=$(tag $seed)
    for n in 10000 50000 100000; do
      [[ $n == 100000 && $seed == 3 ]] && continue   # 10^5: two seeds only (cost)
      [[ -s $D/df_bh_$n$t/track.csv ]] && continue
      $X run --scenario satellite --seed $seed --n $n --ms $MS --r0 $R0 --impl bh --quad 1 --theta 0.5 --threads 24 --eps 0.05 --dt 0.01 --steps 4000 --out_every 0 --diag_every 10 --out $D/df_bh_$n$t | tail -1
    done
    [[ $seed == 12345 ]] && $X run --scenario satellite --n 10000 --ms $MS --r0 $R0 --impl omp --threads 24 --eps 0.05 --dt 0.01 --steps 4000 --out_every 0 --diag_every 10 --out $D/df_direct_10000 | tail -1
  done
fi

sweep_list() { cat <<'LIST'
spin_pp:1.0:0:0:4
spin_pr:1.0:0:180:4
spin_rr:1.0:180:180:4
spin_pperp:1.0:0:90:4
q_0.5:0.5:0:0:4
q_0.25:0.25:0:0:4
q_0.1:0.1:0:0:4
rp_2:0.5:0:0:2
rp_8:0.5:0:0:8
rp_12:0.5:0:0:12
LIST
}
run_one() {  # name:q:incl1:incl2:rp  seed  threads  [n]
  IFS=: read name q i1 i2 rp <<< "$1"; seed=$2; th=$3; n=${4:-8000}
  t=""; [[ $seed != 12345 ]] && t="_s$seed"; [[ $n != 8000 ]] && t="${t}_n$n"
  ./build/nbody run --config configs/halo_n20000.cfg --seed $seed --n $n --mass_ratio $q --incl1 $i1 --incl2 $i2 --omega2 0 --omega1 0 --rp $rp --impl bh --quad 1 --theta 0.5 \
    --threads $th --steps 20000 --out_every 0 --diag_every 100 --final_csv 1 --out data/exp/sweep_$name$t | tail -1 | sed "s/^/$name$t: /"
}
export -f run_one

if [[ $what == all || $what == sweep ]]; then
  for seed in ${@:-12345 2 3}; do
    t0=$(date +%s)
    sweep_list | xargs -P 6 -I{} bash -c "run_one {} $seed 4"
    echo "sweep seed $seed wall: $(( $(date +%s) - t0 )) s" | tee -a output/exp/sweep_wall.txt
  done
fi
if [[ $what == all || $what == single ]]; then
  t0=$(date +%s); run_one spin_pp:1.0:0:0:4 12345 24 8000 | tail -1; echo "single job, 24 threads, spin_pp N=8000: $(( $(date +%s) - t0 )) s" | tee -a output/exp/sweep_wall.txt
fi
if [[ $what == all || $what == resolution ]]; then
  for seed in ${@:-12345}; do for n in 4000 16000 32000 64000; do run_one spin_pp:1.0:0:0:4 $seed 24 $n; done; done
fi
