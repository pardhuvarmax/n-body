#!/usr/bin/env python3
"""Validation, conservation and snapshot figures + Kepler table for docs/report. (Performance figures/tables: scripts/exp_figures.py; physics: scripts/exp_analyze.py.)"""
import csv, pathlib, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
root = pathlib.Path(__file__).resolve().parent.parent; out = root / "output"; fig = root / "docs/report/figures"; fig.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.family": "serif", "font.size": 9, "axes.grid": True, "grid.alpha": .25, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False})
rd = lambda p: list(csv.DictReader(open(p)))
f = lambda rows, k: np.array([float(r[k]) for r in rows])
C = plt.get_cmap("viridis")

# 2 validation
k = rd(out / "kepler_convergence.csv"); t = rd(out / "timestep_sensitivity.csv")
fg, ax = plt.subplots(1, 2, figsize=(7.2, 2.5)); dt = f(k, "dt")
ax[0].loglog(dt, f(k, "max_dE_rel"), "o-", ms=3, label="max $|\\Delta E/E|$"); ax[0].loglog(dt, f(k, "pos_err_after_n_orbits"), "s-", ms=3, label="position error, 10 orbits")
ax[0].loglog(dt, f(k, "max_dL_rel"), "^-", ms=3, label="max $|\\Delta L/L|$"); ax[0].loglog(dt, f(k, "max_dE_rel")[-1] * (dt / dt[-1]) ** 2, "k:", lw=.8, label="$\\propto \\Delta t^2$")
ax[0].set(xlabel="$\\Delta t$", title="(a) Kepler two-body, $e=0.6$"); ax[0].legend(fontsize=6.5)
d2 = f(t, "dt"); ax[1].loglog(d2, f(t, "max_abs_dE_rel"), "o-", ms=3, label="max $|\\Delta E/E_0|$"); ax[1].loglog(d2, f(t, "max_abs_dE_rel")[2] * (d2 / d2[2]) ** 2, "k:", lw=.8, label="$\\propto \\Delta t^2$")
ax[1].set(xlabel="$\\Delta t$", title="(b) encounter, $N=1000$, $T=20$"); ax[1].legend(fontsize=7)
fg.tight_layout(); fg.savefig(fig / "validation.pdf"); plt.close(fg)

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
rows = [f"{int(float(r['steps_per_orbit']))} & {float(r['max_dE_rel']):.2e} & {float(r['pos_err_after_n_orbits']):.2e} & {float(r['max_dL_rel']):.1e} " for r in k]
(root / "docs/report/tab_kepler.tex").write_text(" \\\\\n".join(rows) + "\n")
print("ok")
