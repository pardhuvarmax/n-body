#!/usr/bin/env bash
# Second round of performance experiments (idle machine): parallel tree build, large N, kernel layout/precision + roofline peaks.
set -euo pipefail; cd "$(dirname "$0")/.."
X=./build/nbody; O=output/exp; mkdir -p $O
echo "perf2 start: $(date -Is) profile=$(cat /sys/firmware/acpi/platform_profile) EPP=$(cat /sys/devices/system/cpu/cpu2/cpufreq/energy_performance_preference)" > $O/environment_perf2.txt
# build scaling (serial vs parallel build) vs threads, two problem sizes
for N in 100000 1000000; do for pb in 0 1; do
  $X bhscale --ns $N --threads 1,2,4,8,12,16,24 --theta 0.5 --quad 0 --par_build $pb --build_depth 4 --reps 5 --out $O/bh_buildscale_n${N}_pb$pb.csv > /dev/null
done; done
# N scaling with the parallel build, and strong/weak scaling
$X bhscale --ns 1000,3000,10000,30000,100000,300000,1000000 --threads 24 --theta 0.5 --quad 0 --par_build 1 --build_depth 4 --out $O/bh_scaling_n_q0_pb1.csv > /dev/null
$X bhscale --ns 256000 --threads 1,2,4,8,12,16,20,24 --theta 0.5 --quad 0 --par_build 1 --build_depth 4 --out $O/bh_strong_pb1.csv > /dev/null
for th in 1 2 4 8 16 24; do $X bhscale --ns $((16000*th)) --threads $th --theta 0.5 --quad 0 --par_build 1 --build_depth 4 --out $O/bh_weak_pb1_$th.csv > /dev/null; done
(head -1 $O/bh_weak_pb1_1.csv; for th in 1 2 4 8 16 24; do tail -n +2 $O/bh_weak_pb1_$th.csv; done) > $O/bh_weak_pb1.csv; rm -f $O/bh_weak_pb1_*.csv
# beyond 10^6 particles (serial and parallel build; quadrupole too)
$X bhscale --ns 2000000,4000000 --threads 24 --theta 0.5 --quad 0 --par_build 0 --reps 3 --out $O/bh_big_pb0.csv > /dev/null
$X bhscale --ns 2000000,4000000 --threads 24 --theta 0.5 --quad 0 --par_build 1 --build_depth 4 --reps 3 --out $O/bh_big_pb1.csv > /dev/null
$X bhscale --ns 2000000 --threads 24 --theta 0.5 --quad 1 --par_build 1 --build_depth 4 --reps 3 --out $O/bh_big_q1_pb1.csv > /dev/null
# correctness of the parallel build
$X bhcheck --n 200000 --quad 1 --build_depth 4 --threads 24 > $O/bhcheck.txt
# kernel layout / precision, one P-core, 8 P-cores, all 24 threads
pl() { local s=""; for i in $(seq $1 $2); do s+="{$i},"; done; echo "${s%,}"; }
taskset -c 2 $X kernels --threads 1 --out $O/kernels_1P.csv > /dev/null
OMP_PROC_BIND=close OMP_PLACES="$(pl 0 7)" $X kernels --threads 8 --out $O/kernels_8P.csv > /dev/null
$X kernels --threads 24 --out $O/kernels_24.csv > /dev/null
echo "perf2 done: $(date -Is)" >> $O/environment_perf2.txt
