#!/usr/bin/env python3
"""Light-style figures and LaTeX table fragments for docs/report from the recorded CSVs / frames."""
import csv, pathlib, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
root = pathlib.Path(__file__).resolve().parent.parent; out = root / "output"; fig = root / "docs/report/figures"; fig.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.family": "serif", "font.size": 9, "axes.grid": True, "grid.alpha": .25, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False})
rd = lambda p: list(csv.DictReader(open(p)))
f = lambda rows, k: np.array([float(r[k]) for r in rows])
C = plt.get_cmap("viridis")

# 1 benchmark
b = rd(out / "benchmark.csv"); ns = sorted({int(r["n"]) for r in b})
fg, ax = plt.subplots(1, 3, figsize=(7.2, 2.4))
for k, n in enumerate(ns):
    o = [r for r in b if int(r["n"]) == n and r["impl"] == "omp"]; col = C(k / (len(ns) - 1) * .9)
    ax[0].plot(f(o, "threads"), f(o, "speedup"), "o-", ms=3, color=col, label=f"$N$={n}")
    ax[1].plot(f(o, "threads"), f(o, "efficiency"), "o-", ms=3, color=col)
ax[0].plot([1, 24], [1, 24], "k:", lw=.8, label="ideal"); ax[0].set(xlabel="threads", ylabel="speedup", title="(a) speedup vs serial")
ax[1].set(xlabel="threads", ylabel="efficiency", title="(b) parallel efficiency", ylim=(0, 1.05))
s = [r for r in b if r["impl"] == "seq"]; o24 = [r for r in b if r["impl"] == "omp" and r["threads"] == "24"]
ax[2].loglog(f(s, "n"), f(s, "ms_per_step"), "o-", ms=3, color="k", label="serial"); ax[2].loglog(f(o24, "n"), f(o24, "ms_per_step"), "s-", ms=3, color="C3", label="OpenMP, 24 thr")
nn = np.array([500, 16000.]); ax[2].loglog(nn, .3 * (nn / 500) ** 2, ":", color="gray", label="$\\propto N^2$")
ax[2].set(xlabel="$N$", ylabel="ms / step", title="(c) time per step")
ax[0].legend(fontsize=6, ncol=2); ax[2].legend(fontsize=7)
fg.tight_layout(); fg.savefig(fig / "benchmark.pdf"); plt.close(fg)

# 2 validation
k = rd(out / "kepler_convergence.csv"); t = rd(out / "timestep_sensitivity.csv")
fg, ax = plt.subplots(1, 2, figsize=(7.2, 2.5)); dt = f(k, "dt")
ax[0].loglog(dt, f(k, "max_dE_rel"), "o-", ms=3, label="max $|\\Delta E/E|$"); ax[0].loglog(dt, f(k, "pos_err_after_n_orbits"), "s-", ms=3, label="position error, 10 orbits")
ax[0].loglog(dt, f(k, "max_dL_rel"), "^-", ms=3, label="max $|\\Delta L/L|$"); ax[0].loglog(dt, f(k, "max_dE_rel")[-1] * (dt / dt[-1]) ** 2, "k:", lw=.8, label="$\\propto \\Delta t^2$")
ax[0].set(xlabel="$\\Delta t$", title="(a) Kepler two-body, $e=0.6$"); ax[0].legend(fontsize=6.5)
d2 = f(t, "dt"); ax[1].loglog(d2, f(t, "max_abs_dE_rel"), "o-", ms=3, label="max $|\\Delta E/E_0|$"); ax[1].loglog(d2, f(t, "max_abs_dE_rel")[2] * (d2 / d2[2]) ** 2, "k:", lw=.8, label="$\\propto \\Delta t^2$")
ax[1].set(xlabel="$\\Delta t$", title="(b) encounter, $N=1000$, $T=20$"); ax[1].legend(fontsize=7)
fg.tight_layout(); fg.savefig(fig / "validation.pdf"); plt.close(fg)

# 3 Barnes-Hut
h = rd(out / "barneshut.csv"); fg, ax = plt.subplots(1, 2, figsize=(7.2, 2.4)); bn = sorted({int(r["n"]) for r in h})
for j, n in enumerate(bn):
    r_ = [r for r in h if int(r["n"]) == n]; ax[0].plot(f(r_, "theta"), f(r_, "speedup_vs_direct"), "o-", ms=3, label=f"$N$={n}")
    ax[1].loglog(f(r_, "theta"), f(r_, "rms_rel_force_err"), "o-", ms=3, label=f"$N$={n}")
ax[0].axhline(1, color="k", ls=":", lw=.8); ax[0].set(xlabel="$\\theta$", ylabel="speedup vs direct (16 thr)", title="(a) Barnes--Hut speedup"); ax[0].legend(fontsize=7)
ax[1].set(xlabel="$\\theta$", ylabel="rms relative force error", title="(b) force error")
fg.tight_layout(); fg.savefig(fig / "barneshut.pdf"); plt.close(fg)

# 4 conservation of the two production runs
fg, ax = plt.subplots(1, 2, figsize=(7.2, 2.4))
for name, lab, c in (("merger_n4000", "direct, $N$=4000", "C0"), ("merger_n20000", "Barnes--Hut, $N$=20000", "C3")):
    d = rd(root / "data" / name / "diagnostics.csv"); tm = f(d, "time")
    ax[0].plot(tm, f(d, "dE_rel"), color=c, label=lab); ax[1].semilogy(tm, f(d, "pmag") + 1e-18, color=c, label=lab)
ax[0].set(xlabel="$t$", ylabel="$(E-E_0)/|E_0|$", title="(a) energy drift"); ax[1].set(xlabel="$t$", ylabel="$|\\mathbf{P}|$", title="(b) total momentum"); ax[0].legend(fontsize=7)
fg.tight_layout(); fg.savefig(fig / "conservation.pdf"); plt.close(fg)

# 5 snapshots: scientific view (top) and presentation view with trails (bottom), same times
def prep(im, k=3):  # crop to the central region and max-pool (keeps sparse bright points visible)
    h, w = im.shape[:2]; im = im[int(.12*h):int(.88*h), int(.10*w):int(.90*w), :3]
    h, w = (im.shape[0] // k) * k, (im.shape[1] // k) * k
    return np.clip(im[:h, :w].reshape(h // k, k, w // k, k, 3).max(axis=(1, 3)) * 1.0, 0, 1)
fr = [(80, "t = 20"), (150, "t = 37.5"), (240, "t = 60")]
fg, ax = plt.subplots(2, 3, figsize=(7.2, 2.6))
for r, (mode, lab) in enumerate((("scientific", "scientific view"), ("presentation", "presentation view"))):
    for c, (i, tl) in enumerate(fr):
        im = prep(plt.imread(root / f"output/render_{mode}/frame_{i:05d}.png")); a = ax[r, c]; a.imshow(im); a.axis("off")
        a.set_title(f"{tl}  ({lab})", fontsize=6.5, pad=2)
fg.tight_layout(pad=.2, h_pad=.3, w_pad=.2); fg.savefig(fig / "snapshots.png", dpi=220); plt.close(fg)

# LaTeX tables
rows = []
for n in ns:
    sq = next(r for r in b if int(r["n"]) == n and r["impl"] == "seq"); om = next(r for r in b if int(r["n"]) == n and r["impl"] == "omp" and r["threads"] == "24")
    rows.append(f"{n} & {float(sq['ms_per_step']):.2f} & {float(om['ms_per_step']):.2f} & {float(om['speedup']):.1f} & {float(om['efficiency']):.2f} ")
(root / "docs/report/tab_bench.tex").write_text(" \\\\\n".join(rows) + "\n")
rows = []
for n in (4000, 16000, 64000):
    for th in ("0.3", "0.5", "1"):
        r = next(r for r in h if int(r["n"]) == n and abs(float(r["theta"]) - float(th)) < 1e-9)
        rows.append(f"{n} & {th} & {float(r['t_direct_ms']):.1f} & {float(r['t_bh_ms']):.1f} & {float(r['speedup_vs_direct']):.1f} & {float(r['rms_rel_force_err']):.1e} ")
(root / "docs/report/tab_bh.tex").write_text(" \\\\\n".join(rows) + "\n")
rows = [f"{int(float(r['steps_per_orbit']))} & {float(r['max_dE_rel']):.2e} & {float(r['pos_err_after_n_orbits']):.2e} & {float(r['max_dL_rel']):.1e} " for r in k]
(root / "docs/report/tab_kepler.tex").write_text(" \\\\\n".join(rows) + "\n")
print("ok")
