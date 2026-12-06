#!/usr/bin/env python3
"""Graphic abstract (16:9, 3200x1800, white background) for preprint submission. All numbers are measured values from the paper."""
import pathlib
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
root = pathlib.Path(__file__).resolve().parent.parent; out = root / "data/submission/preprints_org/3_graphic_abstract.png"
INK, DIM, SOFT, LINE = "#14141f", "#6a6a80", "#f6f7fb", "#e4e6ee"
BLUE, ORANGE, GREEN, PURPLE = "#2457d6", "#ec7a08", "#16a06e", "#7650d8"
plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": INK})
W, H = 16, 9
fg = plt.figure(figsize=(W, H), facecolor="white"); bg = fg.add_axes([0, 0, 1, 1]); bg.set_xlim(0, W); bg.set_ylim(0, H); bg.axis("off")
def rbox(x, y, w, h, fc, ec="none", r=0.16, lw=1.0, z=1):
    p = FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}", fc=fc, ec=ec, lw=lw, zorder=z); bg.add_patch(p); return p
bg.add_patch(plt.Rectangle((0, 8.85), W, 0.15, fc=BLUE, ec="none"))
# title
bg.text(0.9, 7.95, "Accuracy and Parallel Scaling of Direct and", fontsize=29, weight="bold", va="center")
t = bg.text(0.9, 7.28, "Barnes–Hut", fontsize=29, weight="bold", va="center", color=BLUE); fg.canvas.draw()
bg.text(0.9 + t.get_window_extent().width / fg.dpi + 0.24, 7.28, "N-Body Solvers", fontsize=29, weight="bold", va="center")
bg.text(0.9, 6.55, "A validated case study on a two-galaxy encounter", fontsize=15, color=DIM, va="center")
# image
x0, y0, w0, h0 = 0.9, 1.45, 7.3, 4.45
for k, a in enumerate((0.03, 0.04, 0.05)): rbox(x0 + 0.04 + 0.03 * k, y0 - 0.06 - 0.03 * k, w0, h0, "#000000", r=0.2, z=0).set_alpha(a)
rbox(x0, y0, w0, h0, "#0a0a14", r=0.2, z=2)
im = plt.imread(root / "docs/images/paraview/large_presentation_t37.5.png")[..., :3]; h, w = im.shape[:2]
a = fg.add_axes([x0 / W, y0 / H, w0 / W, h0 / H], zorder=3); a.axis("off"); img = a.imshow(im[int(.03 * h):int(.97 * h), int(.03 * w):int(.97 * w)], aspect="auto")
clip = FancyBboxPatch((0, 0), 1, 1, boxstyle="round,pad=0,rounding_size=0.025", transform=a.transAxes, fc="none"); a.add_patch(clip); img.set_clip_path(clip)
# three results, generous spacing
tiles = [("40×", ORANGE, "faster than direct summation", "Barnes–Hut at N = 2.56·10⁵, θ = 0.5"),
         ("5.4×", GREEN, "faster tree traversal", "targets visited in tree order, identical forces"),
         ("4.1×", PURPLE, "slower efficiency core", "24 threads reach 77% of the hybrid ceiling")]
tx, tw, th, gap = 8.95, 6.15, 1.35, 0.43
for i, (big, col, head, sub) in enumerate(tiles):
    y = 5.9 - th - i * (th + gap)
    rbox(tx, y, tw, th, SOFT, ec=LINE, r=0.18); bg.add_patch(FancyBboxPatch((tx, y), 0.11, th, boxstyle="round,pad=0,rounding_size=0.05", fc=col, ec="none", zorder=2))
    bg.text(tx + 0.45, y + th / 2, big, fontsize=40, weight="bold", color=col, va="center")
    bg.text(tx + 2.6, y + th / 2 + 0.2, head, fontsize=14, weight="bold", va="center"); bg.text(tx + 2.6, y + th / 2 - 0.25, sub, fontsize=10.6, color=DIM, va="center")
# footer: one quiet line
bg.plot([0.9, 15.1], [0.72, 0.72], color=LINE, lw=1.2)
bg.text(0.9, 0.38, "Validated against Kepler, REBOUND and Chandrasekhar", fontsize=10.5, color=DIM, va="center")
bg.text(15.1, 0.38, "github.com/pardhuvarmax/n-body  ·  doi 10.5281/zenodo.24866500", fontsize=10.5, color=DIM, va="center", ha="right")
fg.savefig(out, dpi=200, facecolor="white"); print("graphic abstract written")
