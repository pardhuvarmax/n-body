#!/usr/bin/env python3
"""Plots from recorded CSVs/VTP: benchmarks, validation, and a matplotlib *diagnostic* check of the
encounter (centre separation). Not the presentation render -- that is ParaView's job."""
import csv, re, sys, pathlib
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = pathlib.Path(__file__).resolve().parent.parent
out = root / "output"; plt.style.use("dark_background")

def rd(p): return list(csv.DictReader(open(p)))
def f(rows, k): return np.array([float(r[k]) for r in rows])

# 1. benchmark
b = rd(out / "benchmark.csv")
ns = sorted({int(r["n"]) for r in b})
fig, ax = plt.subplots(1, 3, figsize=(17, 5))
for n in ns:
    o = [r for r in b if int(r["n"]) == n and r["impl"] == "omp"]
    th = f(o, "threads")
    ax[0].plot(th, f(o, "speedup"), "o-", label=f"N={n}")
    ax[1].plot(th, f(o, "efficiency"), "o-", label=f"N={n}")
s = [r for r in b if r["impl"] == "seq"]
ax[2].loglog(f(s, "n"), f(s, "ms_per_step"), "o-", label="sequential")
for t in (4, 12, 24):
    o = [r for r in b if r["impl"] == "omp" and int(r["threads"]) == t]
    ax[2].loglog(f(o, "n"), f(o, "ms_per_step"), "o-", label=f"OpenMP {t} thr")
nn = np.array([500, 16000.]); ax[2].loglog(nn, 0.3 * (nn / 500) ** 2, "w:", label="$N^2$")
ax[0].plot([1, 24], [1, 24], "w:", label="ideal"); ax[0].set(xlabel="threads", ylabel="speedup vs sequential", title="Speedup")
ax[1].axhline(1, color="w", ls=":"); ax[1].set(xlabel="threads", ylabel="parallel efficiency", title="Efficiency")
ax[2].set(xlabel="N", ylabel="ms / step", title="Time per step")
for a in ax: a.legend(fontsize=8); a.grid(alpha=.2)
fig.suptitle("Direct O(N²) N-body, KDK leapfrog (24-core hybrid CPU, shared with a running VM; min of 5 reps)")
fig.tight_layout(); fig.savefig(out / "benchmark.png", dpi=130); plt.close(fig)

# 2. validation
k = rd(out / "kepler_convergence.csv"); t = rd(out / "timestep_sensitivity.csv")
fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
dt = f(k, "dt")
ax[0].loglog(dt, f(k, "max_dE_rel"), "o-", label="max |ΔE/E|")
ax[0].loglog(dt, f(k, "pos_err_after_n_orbits"), "s-", label="position error after 10 orbits")
ax[0].loglog(dt, f(k, "max_dL_rel"), "^-", label="max |ΔL/L|")
ax[0].loglog(dt, 0.5 * dt**2 / dt[-1]**2 * f(k, "max_dE_rel")[-1] * 1, "w:", label="∝ dt² (2nd order)")
ax[0].set(xlabel="dt", title="Kepler two-body (e=0.6): convergence"); ax[0].legend(fontsize=8)
d2 = f(t, "dt")
ax[1].loglog(d2, f(t, "max_abs_dE_rel"), "o-", label="max |ΔE/E0|")
ax[1].loglog(d2, f(t, "max_abs_dE_rel")[2] * (d2 / d2[2])**2, "w:", label="∝ dt²")
ax[1].set(xlabel="dt", title="Galaxy encounter N=1000, T=20: energy error"); ax[1].legend(fontsize=8)
for a in ax: a.grid(alpha=.2)
fig.tight_layout(); fig.savefig(out / "validation.png", dpi=130); plt.close(fig)

# 3. main run: conservation + centre separation (galaxy-1 vs galaxy-2 bulge particles are ids 0 and n1)
run = root / "data/merger_n4000"
d = rd(run / "diagnostics.csv"); tm = f(d, "time")
fig, ax = plt.subplots(1, 3, figsize=(16, 4.5))
ax[0].plot(tm, f(d, "dE_rel")); ax[0].set(xlabel="t", title="Energy drift (E-E0)/|E0|")
ax[1].semilogy(tm, f(d, "pmag") + 1e-18); ax[1].set(xlabel="t", title="|total momentum| (initially 0)")
sep = []
def pts(path):
    txt = open(path).read()
    m = re.search(r'<Points>.*?format="ascii">\s*(.*?)</DataArray>', txt, re.S)
    ids = re.search(r'Name="galaxy_id".*?>\s*(.*?)</DataArray>', txt, re.S)
    return np.fromstring(m.group(1), sep=" ").reshape(-1, 3), np.fromstring(ids.group(1), sep=" ", dtype=int)
tf = []
for i, p in enumerate(sorted(run.glob("frame_*.vtp"))):
    P, g = pts(p); n1 = int((g == 0).sum())
    sep.append(np.linalg.norm(P[0] - P[n1])); tf.append(i * 0.5)
ax[2].plot(tf, sep); ax[2].set(xlabel="t", title="Separation of the two central (bulge) particles")
print(f"initial separation {sep[0]:.2f}, minimum {min(sep):.2f} at t={tf[int(np.argmin(sep))]:.1f}")
for a in ax: a.grid(alpha=.2)
fig.tight_layout(); fig.savefig(out / "run_conservation.png", dpi=130)
