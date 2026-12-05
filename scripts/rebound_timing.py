#!/usr/bin/env python3
"""Head-to-head timing and force accuracy against REBOUND (leapfrog; direct 'basic' and 'tree' gravity) on the SAME initial
conditions as our C++ solvers (data/exp/ic_<N>/frame_00000.vtp written by scripts/exp_rebound.sh). Output: output/exp/rebound_timing.csv"""
import re, sys, time, pathlib, numpy as np, rebound
root = pathlib.Path(__file__).resolve().parent.parent
EPS, DT, REPS, STEPS = 0.05, 0.005, 5, 10

def load(p):
    t = open(p).read()
    grab = lambda name, nc: np.fromstring(re.search(r'Name="%s"[^>]*>\s*(.*?)</DataArray>' % name, t, re.S).group(1), sep=" ").reshape(-1, nc)
    P = np.fromstring(re.search(r'<Points>.*?format="ascii">\s*(.*?)</DataArray>', t, re.S).group(1), sep=" ").reshape(-1, 3)
    return P, grab("velocity", 3), grab("mass", 1)[:, 0]

def make(P, V, M, grav, theta=0.5):
    s = rebound.Simulation(); s.G = 1.0; s.softening = EPS; s.gravity = grav; s.integrator = "leapfrog"; s.dt = DT
    if grav == "tree": s.boundary = "open"; s.root_size = 200.0; s.opening_angle2 = theta ** 2
    for i in range(len(M)): s.add(m=M[i], x=P[i,0], y=P[i,1], z=P[i,2], vx=V[i,0], vy=V[i,1], vz=V[i,2])
    return s

def acc(s):
    s.dt = 1e-12; s.integrate(s.t + 2e-12, exact_finish_time=0)
    return np.array([[p.ax, p.ay, p.az] for p in s.particles])

def time_steps(s):
    s.dt = DT; ts = []
    s.integrate(s.t + DT, exact_finish_time=0)  # warm-up
    for _ in range(REPS):
        t0 = time.perf_counter(); s.integrate(s.t + STEPS * DT, exact_finish_time=0); ts.append((time.perf_counter() - t0) / STEPS)
    return 1e3 * np.median(ts), 1e3 * min(ts), 1e3 * max(ts)

rows = ["n,impl,theta,threads,ms_per_step_median,ms_per_step_min,ms_per_step_max,rms_rel_force_err,p99_rel_force_err"]
ns = [int(x) for x in sys.argv[1].split(",")] if len(sys.argv) > 1 else [2000, 4000, 8000, 16000]
thetas_tree = [0.3, 0.5, 0.7, 1.0]
for n in ns:
    P, V, M = load(root / f"data/exp/ic_{n}/frame_00000.vtp")
    # direct, 1 thread, then check whether this build has OpenMP (threads=24 should then be faster)
    for th in (1, 24):
        rebound.omp_set_num_threads(th); s = make(P, V, M, "basic")
        m, lo, hi = time_steps(s); rows.append(f"{n},basic,,{th},{m:.3f},{lo:.3f},{hi:.3f},0,0"); print(rows[-1], flush=True)
    rebound.omp_set_num_threads(1)
    if n <= 16000:
        sref = make(P, V, M, "basic"); aref = acc(sref)
    for th in thetas_tree:
        s = make(P, V, M, "tree", th); a = acc(s)
        e = np.linalg.norm(a - aref, axis=1) / np.linalg.norm(aref, axis=1) if n <= 16000 else np.array([np.nan])
        s = make(P, V, M, "tree", th); m, lo, hi = time_steps(s)
        rows.append(f"{n},tree,{th},1,{m:.3f},{lo:.3f},{hi:.3f},{np.sqrt((e**2).mean()):.4e},{np.percentile(e,99):.4e}"); print(rows[-1], flush=True)
(root / "output/exp/rebound_timing.csv").write_text("\n".join(rows) + "\n")
