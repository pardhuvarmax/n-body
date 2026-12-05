#!/usr/bin/env bash
# Performance experiments (run on an otherwise idle machine). Results -> output/exp/*.csv and output/benchmark.csv
set -euo pipefail; cd "$(dirname "$0")/.."
X=./build/nbody; O=output/exp; mkdir -p $O
{
  echo "date: $(date -Is)"; echo "kernel: $(uname -r)"; echo "cpu: $(lscpu | sed -n 's/^Model name: *//p')"
  echo "P-cores: $(cat /sys/devices/cpu_core/cpus)  E-cores: $(cat /sys/devices/cpu_atom/cpus)"
  echo "governor: $(cat /sys/devices/system/cpu/cpu0/cpufreq/scaling_governor)  no_turbo: $(cat /sys/devices/system/cpu/intel_pstate/no_turbo)"
  echo "platform_profile: $(cat /sys/firmware/acpi/platform_profile 2>/dev/null)  EPP: $(cat /sys/devices/system/cpu/cpu0/cpufreq/energy_performance_preference)  max_freq_kHz: $(cat /sys/devices/system/cpu/cpu2/cpufreq/scaling_max_freq)"
  echo "AC online: $(cat /sys/class/power_supply/*/online 2>/dev/null | tr '\n' ' ')"
  for c in 2 12; do echo "effective clock under load, cpu$c: $(taskset -c $c perf stat -x, -e cycles:u,task-clock:u $X bench --ns 4000 --threads 1 --steps 10 --reps 3 --warmup_s 0 --out /dev/null 2>&1 >/dev/null | awk -F, '/cycles/{c=$1} /task-clock/{t=$1} END{printf "%.2f GHz", c/t/1e6}')"; done
  echo "mem: $(free -g | awk '/Mem:/{print $2}') GiB"; echo "compiler: $(g++ --version | head -1)"
  echo "loadavg at start: $(cat /proc/loadavg)"
} > $O/environment.txt

# single-thread speed of every core (N=4000), pinned
echo "cpu,ms_per_step_median,ms_per_step_min,ms_per_step_max" > $O/per_core.csv
for c in $(seq 0 23); do taskset -c $c $X bench --ns 4000 --threads 1 --steps 10 --reps 5 --baseline omp1 --out /dev/null | awk -F, -v c=$c '$1=="omp"{printf "%d,%s,%s,%s\n",c,$11,$12,$13}' >> $O/per_core.csv; done
# A. direct summation: serial vs OpenMP, median/min/max over 9 repeats
$X bench --ns 500,1000,2000,4000,8000,16000 --threads 2,4,8,12,16,20,24 --steps 20 --reps 9 --out output/benchmark.csv > /dev/null
# B. core-type pinning (N=16000), speedup relative to a single thread of the SAME core type
pl() { local s=""; for i in $(seq $1 $2); do s+="{$i},"; done; echo "${s%,}"; }
OMP_PROC_BIND=close OMP_PLACES="$(pl 0 7)"  $X bench --ns 16000 --threads 1,2,4,6,8 --steps 10 --reps 9 --baseline omp1 --out $O/pin_P.csv >/dev/null
OMP_PROC_BIND=close OMP_PLACES="$(pl 8 23)" $X bench --ns 16000 --threads 1,2,4,8,12,16 --steps 10 --reps 9 --baseline omp1 --out $O/pin_E.csv >/dev/null
OMP_PROC_BIND=close OMP_PLACES="$(pl 0 23)" $X bench --ns 16000 --threads 1,2,4,8,12,16,20,24 --steps 10 --reps 9 --baseline omp1 --out $O/pin_all.csv >/dev/null
# C. Barnes-Hut accuracy/cost: monopole & quadrupole, theta sweep, three N
$X bhtest --ns 16000,64000,256000 --thetas 0.2,0.3,0.4,0.5,0.6,0.7,0.8,1.0,1.2 --quads 0,1 --threads 24 --reps 7 --out output/barneshut.csv >/dev/null
# D. Barnes-Hut build/traverse breakdown, strong and weak scaling
$X bhscale --ns 1000,3000,10000,30000,100000,300000,1000000 --threads 24 --theta 0.5 --quad 0 --out $O/bh_scaling_n_q0.csv >/dev/null
$X bhscale --ns 1000,3000,10000,30000,100000,300000,1000000 --threads 24 --theta 0.5 --quad 1 --out $O/bh_scaling_n_q1.csv >/dev/null
$X bhscale --ns 256000 --threads 1,2,4,8,12,16,20,24 --theta 0.5 --quad 0 --out $O/bh_strong.csv >/dev/null
rm -f $O/bh_weak.csv
for th in 1 2 4 8 16 24; do $X bhscale --ns $((16000*th)) --threads $th --theta 0.5 --quad 0 --out $O/bh_weak_$th.csv >/dev/null; done
(head -1 $O/bh_weak_1.csv; for th in 1 2 4 8 16 24; do tail -n +2 $O/bh_weak_$th.csv; done) > $O/bh_weak.csv; rm -f $O/bh_weak_*.csv
echo "perf experiments done: $(date -Is)" >> $O/environment.txt
