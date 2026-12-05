#!/usr/bin/env python3
"""Validation figure + Kepler table for docs/paper. (Performance figures/tables: scripts/exp_figures.py; physics: scripts/exp_analyze.py.)"""
import csv, pathlib, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
root = pathlib.Path(__file__).resolve().parent.parent; out = root / "output"; fig = root / "docs/paper/figures"; fig.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.family": "serif", "font.size": 9, "axes.grid": True, "grid.alpha": .25, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False})

from matplotlib.ticker import NullFormatter, LogLocator, FuncFormatter
def _fmt(v, _=None):
    if v >= 1e6: return f"{v / 1e6:g}M"
    if v >= 1e3: return f"{v / 1e3:g}k"
    if v >= 0.01: return f"{v:g}"
    return f"{v:.0e}".replace("e-0", "e-")
def tidy(fg):
    """Log axes: no crowded minor-tick labels; on axes spanning < 2.2 decades label 1-2-5 ticks compactly."""
    for a in fg.axes:
        for axis, sc, lim in ((a.xaxis, a.get_xscale(), a.get_xlim()), (a.yaxis, a.get_yscale(), a.get_ylim())):
            if sc != "log": continue
            axis.set_minor_formatter(NullFormatter())
            if np.log10(lim[1] / lim[0]) < 2.2:
                axis.set_major_locator(LogLocator(base=10, subs=(1, 2, 5))); axis.set_major_formatter(FuncFormatter(_fmt))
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
fg.tight_layout(); tidy(fg); fg.savefig(fig / "validation.pdf"); plt.close(fg)

# LaTeX tables
rows = [f"{int(float(r['steps_per_orbit']))} & {float(r['max_dE_rel']):.2e} & {float(r['pos_err_after_n_orbits']):.2e} & {float(r['max_dL_rel']):.1e} " for r in k]
(root / "docs/paper/tab_kepler.tex").write_text(" \\\\\n".join(rows) + "\n")
print("ok")
