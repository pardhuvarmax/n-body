#!/usr/bin/env python3
"""Independent cross-check against REBOUND (IAS15 + direct/tree gravity) using the *same* initial conditions
that the C++ code wrote (data/rebound_check/*.vtp, accel dumps). Run via scripts/rebound_check.sh."""
import re, sys, pathlib, numpy as np, rebound
root = pathlib.Path(__file__).resolve().parent.parent; d = root / "data/rebound_check"
EPS, T, THETA = 0.05, 3.0, 0.5

def load(p):
    t = open(p).read()
    grab = lambda name, nc: np.fromstring(re.search(r'Name="%s"[^>]*>\s*(.*?)</DataArray>' % name, t, re.S).group(1), sep=" ").reshape(-1, nc)
    P = np.fromstring(re.search(r'<Points>.*?format="ascii">\s*(.*?)</DataArray>', t, re.S).group(1), sep=" ").reshape(-1, 3)
    return P, grab("velocity", 3), grab("mass", 1)[:, 0]

P0, V0, M = load(d / "frame_00000.vtp"); P1, V1, _ = load(d / "frame_00001.vtp")
N = len(M); print(f"N = {N}, softening = {EPS}")

def make(grav="basic", integ="ias15"):
    s = rebound.Simulation(); s.G = 1.0; s.softening = EPS; s.gravity = grav; s.integrator = integ
    if grav == "tree":
        s.boundary = "open"; s.root_size = 200.0; s.opening_angle2 = THETA ** 2
    for i in range(N): s.add(m=M[i], x=P0[i,0], y=P0[i,1], z=P0[i,2], vx=V0[i,0], vy=V0[i,1], vz=V0[i,2])
    return s
def accs(s):
    s.integrate(s.t + 2 * s.dt)  # a couple of 1e-9 steps: positions unchanged to ~1e-9, accelerations populated
    return np.array([[p.ax, p.ay, p.az] for p in s.particles])
def relerr(a, ref): return np.linalg.norm(a - ref, axis=1) / np.linalg.norm(ref, axis=1)
def stats(name, e): print(f"  {name:44s} rms {np.sqrt((e**2).mean()):.3e}  p99 {np.percentile(e,99):.3e}  max {e.max():.3e}")

# --- 1. forces at t=0
sim = make("basic", "leapfrog"); sim.dt = 1e-9; ref = accs(sim)
mine = np.loadtxt(d / "accel_seq.csv", delimiter=",", skiprows=1); mybh = np.loadtxt(d / "accel_bh.csv", delimiter=",", skiprows=1)
tree = make("tree", "leapfrog"); tree.dt = 1e-9; atree = accs(tree)
print("Relative force error at t=0 (reference = REBOUND direct summation):")
stats("C++ direct (seq)  vs REBOUND direct", relerr(mine, ref))
stats(f"C++ Barnes-Hut theta={THETA} vs REBOUND direct", relerr(mybh, ref))
stats(f"REBOUND tree theta={THETA}  vs REBOUND direct", relerr(atree, ref))

# --- 2. trajectories to T with IAS15 (adaptive, ~1e-16 accuracy) vs C++ leapfrog dt=5e-4
s = make("basic", "ias15"); s.integrate(T)
Pr = np.array([[p.x, p.y, p.z] for p in s.particles]); Vr = np.array([[p.vx, p.vy, p.vz] for p in s.particles])
dpos = np.linalg.norm(P1 - Pr, axis=1); dvel = np.linalg.norm(V1 - Vr, axis=1)
scale = np.linalg.norm(Pr - Pr.mean(0), axis=1).mean()
print(f"\nPositions at T={T}: C++ leapfrog (dt=5e-4) vs REBOUND IAS15  (mean |r| = {scale:.2f})")
print(f"  |dx|: rms {np.sqrt((dpos**2).mean()):.3e}  median {np.median(dpos):.3e}  p99 {np.percentile(dpos,99):.3e}  max {dpos.max():.3e}")
print(f"  |dv|: rms {np.sqrt((dvel**2).mean()):.3e}  max {dvel.max():.3e}")
# energy with softened potential computed identically for both end states
def energy(P, V):
    ke = 0.5 * (M * (V**2).sum(1)).sum(); D = P[:, None] - P[None]; r = np.sqrt((D**2).sum(2) + EPS**2)
    pe = -0.5 * (M[:, None] * M[None] / r)[~np.eye(N, dtype=bool)].sum(); return ke + pe
E0, Ec, Er = energy(P0, V0), energy(P1, V1), energy(Pr, Vr)
print(f"  energy (softened): E0={E0:.8f}  C++ dE/E0={(Ec-E0)/abs(E0):.2e}  IAS15 dE/E0={(Er-E0)/abs(E0):.2e}")
