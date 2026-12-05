#!/usr/bin/env python3
"""Matplotlib visualisation figures for the paper (merger-sweep final states and the resolution study)."""
import pathlib, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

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
f = lambda rows, k: np.array([float(r[k]) if r[k] != "" else np.nan for r in rows])
C = plt.get_cmap("viridis")
def eb(a, rows, x, ymed, ylo, yhi, **kw):
    y = f(rows, ymed); a.errorbar(f(rows, x), y, yerr=[y - f(rows, ylo), f(rows, yhi) - y], capsize=1.5, **kw)


root = pathlib.Path(__file__).resolve().parent.parent; out = root / "docs/paper/figures"
out.mkdir(exist_ok=True)
# NOTE: the large ParaView screenshots in the paper come from visualization/render_paper.py (see its header); this script makes the matplotlib figures only.

# larger final-state grid of the ten merger-sweep configurations (seed 12345, N = 8000), from data/exp/sweep_<name>/final.csv (no potential needed)
names = ["spin_pp", "spin_pr", "spin_rr", "spin_pperp", "q_0.5", "q_0.25", "q_0.1", "rp_2", "rp_8", "rp_12"]
titles = ["pro-pro, $q$=1", "pro-retro, $q$=1", "retro-retro, $q$=1", "pro-polar, $q$=1", "$q$=0.5", "$q$=0.25", "$q$=0.1", "$r_p$=2", "$r_p$=8", "$r_p$=12"]
fg, ax = plt.subplots(2, 5, figsize=(7.2, 4.0))
for a, nm, tt in zip(ax.ravel(), names, titles):
    d = np.genfromtxt(root / f"data/exp/sweep_{nm}/final.csv", delimiter=",", names=True); b = d["comp"] != 2
    for g, c in ((0, "#1f77b4"), (1, "#d62728")): s = b & (d["gal"] == g); a.plot(d["x"][s], d["y"][s], ".", ms=1.1, color=c, alpha=.7)
    a.set_xlim(-25, 25); a.set_ylim(-25, 25); a.set_aspect("equal"); a.set_xticks([]); a.set_yticks([]); a.set_title(tt, fontsize=7, pad=2)
fg.tight_layout(pad=.3); tidy(fg); fg.savefig(out / "sweep_final.png", dpi=300); plt.close(fg); print("sweep_final.png written")

# resolution figure from output/exp/resolution.csv (means/s.d.) and the track files (separation vs time); no potential needed
import csv, re
R = list(csv.DictReader(open(root / "output/exp/resolution.csv"))); ns = [int(r["n"]) for r in R]; fg, ax = plt.subplots(1, 3, figsize=(7.2, 2.4))
ax[0].errorbar(ns, [100 * float(r["unbound_mean"]) for r in R], yerr=[100 * float(r["unbound_sd"]) for r in R], fmt="o-", ms=3, capsize=2, lw=.9); ax[0].set(xscale="log", xlabel="$N$", ylabel="unbound baryons (%)", title="(a) unbound fraction")
ax[1].errorbar(ns, [float(r["r90_gal1_mean"]) for r in R], yerr=[float(r["r90_gal1_sd"]) for r in R], fmt="o-", ms=3, capsize=2, lw=.9, label="galaxy 1")
ax[1].errorbar(ns, [float(r["r90_gal2_mean"]) for r in R], yerr=[float(r["r90_gal2_sd"]) for r in R], fmt="s-", ms=3, capsize=2, lw=.9, label="galaxy 2"); ax[1].set(xscale="log", xlabel="$N$", ylabel="$r_{90}$", title="(b) disk extent (mean $\\pm$ s.d.)"); ax[1].legend(fontsize=6)
for a in ax[:2]: a.set_xticks(ns); a.set_xticklabels([f"{n // 1000}k" for n in ns], fontsize=6.5); a.minorticks_off()
for k, n in enumerate(ns):
    dirs = [root / "data/exp" / (f"sweep_spin_pp_n{n}" if n != 8000 else "sweep_spin_pp")] + [root / "data/exp" / (f"sweep_spin_pp_s{s}_n{n}" if n != 8000 else f"sweep_spin_pp_s{s}") for s in (2, 3)]
    for j, d in enumerate(dirs):
        if not (d / "track.csv").exists(): continue
        tr = np.genfromtxt(d / "track.csv", delimiter=",", names=True); sep = np.sqrt((tr["x0"] - tr["x1"]) ** 2 + (tr["y0"] - tr["y1"]) ** 2 + (tr["z0"] - tr["z1"]) ** 2)
        ax[2].plot(tr["time"], sep, lw=1 if j == 0 else .5, alpha=1 if j == 0 else .4, color=f"C{k}", label=f"$N$={n}" if j == 0 else None)
ax[2].set(xlabel="$t$", ylabel="bulge separation", yscale="log", title="(c) separation"); ax[2].legend(fontsize=5.5)
fg.tight_layout(); tidy(fg); fg.savefig(out / "resolution.pdf"); plt.close(fg); print("resolution.pdf written")

# full-page grid of ParaView snapshots (scripts/render_paper_grid.sh): rows = times, columns = scientific | presentation view
rows = [(90, 22.5), (110, 27.5), (130, 32.5), (150, 37.5), (180, 45.0), (240, 60.0)]
def crop(path, k=1):
    im = plt.imread(path)[..., :3]; h, w = im.shape[:2]; im = im[int(.04 * h):int(.96 * h), int(.04 * w):int(.96 * w)]
    return im
if all((root / f"data/exp/paperviz/grid_{m}_{i}.png").exists() for i, _ in rows for m in ("scientific", "presentation")):
    fg, ax = plt.subplots(len(rows), 2, figsize=(7.2, 9.0))
    for r, (i, tm) in enumerate(rows):
        for c, m in enumerate(("scientific", "presentation")):
            a = ax[r, c]; a.imshow(crop(root / f"data/exp/paperviz/grid_{m}_{i}.png"), aspect="auto"); a.set_xticks([]); a.set_yticks([])
            for sp in a.spines.values(): sp.set_visible(False)
            a.text(0.015, 0.93, f"$t={tm:g}$", transform=a.transAxes, color="#dddde8", fontsize=8, va="top")
            if r == 0: a.set_title("scientific view" if c == 0 else "presentation view (speed, trails)", fontsize=8.5, pad=3)
    fg.subplots_adjust(left=0.005, right=0.995, top=0.972, bottom=0.005, wspace=0.015, hspace=0.015); tidy(fg); fg.savefig(out / "paraview_grid.png", dpi=200); plt.close(fg); print("paraview_grid.png written")
    # frames only (no captions, no labels): 6 rows (times) x 2 columns (scientific | presentation), thin black gaps
    import subprocess
    fs = [str(root / f"data/exp/paperviz/grid_{m}_{i}.png") for i, _ in rows for m in ("scientific", "presentation")]
    (root / "docs/images").mkdir(exist_ok=True)
    subprocess.run(["magick", "montage", *fs, "-tile", "2x6", "-geometry", "+6+6", "-background", "#2a2a38", str(root / "docs/images/paraview/grid_all_frames.png")], check=True); print("docs/images/paraview/grid_all_frames.png written")
