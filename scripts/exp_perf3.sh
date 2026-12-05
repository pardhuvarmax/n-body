#!/usr/bin/env bash
# Barnes-Hut suite re-run with the tree-order target walk (walk_order=1, now the default). Needs an idle machine.
# The earlier results (walk_order off) are kept in output/exp/prewalk/.
set -euo pipefail; cd "$(dirname "$0")/.."
X=./build/nbody; O=output/exp; mkdir -p $O/prewalk
cp -n output/barneshut.csv $O/prewalk/ 2>/dev/null || true
for f in bh_scaling_n_q0 bh_scaling_n_q1 bh_strong bh_weak bh_scaling_n_q0_pb1 bh_strong_pb1 bh_weak_pb1 bh_big_pb0 bh_big_pb1 bh_big_q1_pb1 bh_buildscale_n100000_pb0 bh_buildscale_n100000_pb1 bh_buildscale_n1000000_pb0 bh_buildscale_n1000000_pb1 ours_bh_vs_rebound ours_bh_1thread_n16000; do cp -n $O/$f.csv $O/prewalk/ 2>/dev/null || true; done
echo "perf3 start: $(date -Is) profile=$(cat /sys/firmware/acpi/platform_profile)" > $O/environment_perf3.txt
$X bhtest --ns 16000,64000,256000 --thetas 0.2,0.3,0.4,0.5,0.6,0.7,0.8,1.0,1.2 --quads 0,1 --threads 24 --reps 7 --out output/barneshut.csv > /dev/null
for q in 0 1; do $X bhscale --ns 1000,3000,10000,30000,100000,300000,1000000 --threads 24 --theta 0.5 --quad $q --out $O/bh_scaling_n_q$q.csv > /dev/null; done
$X bhscale --ns 256000 --threads 1,2,4,8,12,16,20,24 --theta 0.5 --quad 0 --out $O/bh_strong.csv > /dev/null
for th in 1 2 4 8 16 24; do $X bhscale --ns $((16000*th)) --threads $th --theta 0.5 --quad 0 --out $O/bh_weak_$th.csv > /dev/null; done
(head -1 $O/bh_weak_1.csv; for th in 1 2 4 8 16 24; do tail -n +2 $O/bh_weak_$th.csv; done) > $O/bh_weak.csv; rm -f $O/bh_weak_?.csv $O/bh_weak_??.csv
# parallel-build variants
$X bhscale --ns 1000,3000,10000,30000,100000,300000,1000000 --threads 24 --theta 0.5 --quad 0 --par_build 1 --build_depth 4 --out $O/bh_scaling_n_q0_pb1.csv > /dev/null
$X bhscale --ns 256000 --threads 1,2,4,8,12,16,20,24 --theta 0.5 --quad 0 --par_build 1 --build_depth 4 --out $O/bh_strong_pb1.csv > /dev/null
for th in 1 2 4 8 16 24; do $X bhscale --ns $((16000*th)) --threads $th --theta 0.5 --quad 0 --par_build 1 --build_depth 4 --out $O/bh_weak_pb1_$th.csv > /dev/null; done
(head -1 $O/bh_weak_pb1_1.csv; for th in 1 2 4 8 16 24; do tail -n +2 $O/bh_weak_pb1_$th.csv; done) > $O/bh_weak_pb1.csv; rm -f $O/bh_weak_pb1_?.csv $O/bh_weak_pb1_??.csv
for N in 100000 1000000; do for pb in 0 1; do $X bhscale --ns $N --threads 1,2,4,8,12,16,24 --theta 0.5 --quad 0 --par_build $pb --build_depth 4 --reps 5 --out $O/bh_buildscale_n${N}_pb$pb.csv > /dev/null; done; done
$X bhscale --ns 2000000,4000000 --threads 24 --theta 0.5 --quad 0 --par_build 0 --reps 3 --out $O/bh_big_pb0.csv > /dev/null
$X bhscale --ns 2000000,4000000 --threads 24 --theta 0.5 --quad 0 --par_build 1 --build_depth 4 --reps 3 --out $O/bh_big_pb1.csv > /dev/null
$X bhscale --ns 2000000 --threads 24 --theta 0.5 --quad 1 --par_build 1 --build_depth 4 --reps 3 --out $O/bh_big_q1_pb1.csv > /dev/null
# head-to-head with REBOUND: our side only (REBOUND timings are unchanged)
$X bhscale --ns 2000,4000,8000,16000 --threads 1,24 --theta 0.5 --quad 0 --reps 9 --out $O/ours_bh_vs_rebound.csv > /dev/null
$X bhtest --ns 16000 --thetas 0.3,0.5,0.7,1.0 --quads 0 --threads 1 --reps 3 --out $O/ours_bh_1thread_n16000.csv > /dev/null
echo "perf3 done: $(date -Is)" >> $O/environment_perf3.txt
