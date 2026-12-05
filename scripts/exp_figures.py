#!/usr/bin/env python3
"""Performance figures + LaTeX table fragments for the report from output/benchmark.csv, output/barneshut.csv and output/exp/*.csv."""
import csv, pathlib, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
root = pathlib.Path(__file__).resolve().parent.parent; out = root / "output"; O = out / "exp"; fig = root / "docs/paper/figures"; rep = root / "docs/paper"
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
f = lambda rows, k: np.array([float(r[k]) if r[k] != "" else np.nan for r in rows])
C = plt.get_cmap("viridis")
def eb(a, rows, x, ymed, ylo, yhi, **kw):
    y = f(rows, ymed); a.errorbar(f(rows, x), y, yerr=[y - f(rows, ylo), f(rows, yhi) - y], capsize=1.5, **kw)

# 1. direct benchmark with min--max bars
b = rd(out / "benchmark.csv"); ns = sorted({int(r["n"]) for r in b}); fg, ax = plt.subplots(1, 3, figsize=(7.2, 2.4))
for k, n in enumerate(ns):
    o = [r for r in b if int(r["n"]) == n and r["impl"] == "omp"]; col = C(k / (len(ns) - 1) * .9)
    ax[0].plot(f(o, "threads"), f(o, "speedup"), "o-", ms=3, lw=.9, color=col, label=f"$N$={n}"); ax[1].plot(f(o, "threads"), f(o, "efficiency"), "o-", ms=3, lw=.9, color=col)
ax[0].plot([1, 24], [1, 24], "k:", lw=.8, label="ideal"); ax[0].set(xlabel="threads", ylabel="speedup vs serial", title="(a) speedup"); ax[0].legend(fontsize=5.5, ncol=2)
ax[1].set(xlabel="threads", ylabel="efficiency", title="(b) parallel efficiency", ylim=(0, 1.05))
s = [r for r in b if r["impl"] == "seq"]; o24 = [r for r in b if r["impl"] == "omp" and r["threads"] == "24"]
eb(ax[2], s, "n", "ms_per_step_median", "ms_per_step_min", "ms_per_step_max", fmt="o-", ms=3, lw=.9, color="k", label="serial"); eb(ax[2], o24, "n", "ms_per_step_median", "ms_per_step_min", "ms_per_step_max", fmt="s-", ms=3, lw=.9, color="C3", label="OpenMP, 24 thr")
nn = np.array([500, 16000.]); ax[2].plot(nn, .3 * (nn / 500) ** 2, ":", color="gray", label="$\\propto N^2$"); ax[2].set(xscale="log", yscale="log", xlabel="$N$", ylabel="ms / step", title="(c) time per step"); ax[2].legend(fontsize=6)
fg.tight_layout(); tidy(fg); fg.savefig(fig / "benchmark.pdf"); plt.close(fg)
rows = []
for n in ns:
    sq = next(r for r in b if int(r["n"]) == n and r["impl"] == "seq"); om = next(r for r in b if int(r["n"]) == n and r["impl"] == "omp" and r["threads"] == "24")
    rows.append(f"{n} & {float(sq['ms_per_step_median']):.2f} ({float(sq['ms_per_step_min']):.2f}--{float(sq['ms_per_step_max']):.2f}) & {float(om['ms_per_step_median']):.2f} ({float(om['ms_per_step_min']):.2f}--{float(om['ms_per_step_max']):.2f}) & {float(om['speedup']):.1f} & {float(om['efficiency']):.2f} ")
(rep / "tab_bench.tex").write_text(" \\\\\n".join(rows) + "\n")

# 2. core-type pinning
fg, ax = plt.subplots(1, 3, figsize=(7.2, 2.4)); P = rd(O / "pin_P.csv"); E = rd(O / "pin_E.csv"); A = rd(O / "pin_all.csv")
for rows_, lab, mk, col in ((P, "P-cores only", "o", "C0"), (E, "E-cores only", "s", "C3"), (A, "close, 0–23 (P first)", "^", "C2")):
    eb(ax[0], rows_, "threads", "ms_per_step_median", "ms_per_step_min", "ms_per_step_max", fmt=mk + "-", ms=3, lw=.9, color=col, label=lab)
    thr = f(rows_, "threads"); y = 16000 * 15999 / (f(rows_, "ms_per_step_median") * 1e-3) / 1e9
    ax[1].plot(thr, y, mk + "-", ms=3, lw=.9, color=col, label=lab)
ax[0].set(xscale="log", yscale="log", xlabel="threads", ylabel="ms / step ($N$=16000)", title="(a) time per step"); ax[0].legend(fontsize=6)
ax[1].set(xlabel="threads", ylabel="throughput (G pair/s)", title="(b) throughput"); 
t1P = 2 * f(P, "ms_per_step_median")[1]  # steady-state single P-core time (2 x the 2-thread time); the 1-thread run shows intermittent clock boosts
print('P-core reference ms/step', t1P, ' E-core 1-thread', f(E, 'ms_per_step_median')[0], ' ratio', f(E, 'ms_per_step_median')[0]/t1P)
for rows_, mk, col in ((P, "o", "C0"), (E, "s", "C3"), (A, "^", "C2")): ax[2].plot(f(rows_, "threads"), 1e3 / f(rows_, "ms_per_step_median") / (1e3 / t1P), mk + "-", ms=3, lw=.9, color=col)
ax[2].plot([1, 24], [1, 24], "k:", lw=.8); ax[2].axhline(8 + 16 * t1P / f(E, 'ms_per_step_median')[0], color="gray", ls="--", lw=.8); ax[2].text(1.5, 8 + 16 * t1P / f(E, 'ms_per_step_median')[0] + .5, "hybrid ceiling (8 P + 16 E)", fontsize=6); ax[2].set(xlabel="threads", ylabel="speed relative to 1 P-core", title="(c) P-core equivalents")
fg.tight_layout(); tidy(fg); fg.savefig(fig / "pinning.pdf"); plt.close(fg)

# 3. Barnes-Hut Pareto: force error vs time
h = rd(out / "barneshut.csv"); bn = sorted({int(r["n"]) for r in h}); fg, ax = plt.subplots(1, len(bn), figsize=(7.2, 2.5), sharey=True)
for a, n in zip(ax, bn):
    r_ = [r for r in h if int(r["n"]) == n]; td = float(r_[0]["t_direct_ms"]); a.axvline(td, color="k", ls="--", lw=.8)
    a.text(td * 0.97, 3e-1, "direct\n(exact)", ha="right", va="top", fontsize=6)
    for q, mk, col, lab in ((0, "o", "C0", "BH monopole"), (1, "s", "C3", "BH quadrupole")):
        rr = sorted([r for r in r_ if int(r["quad"]) == q], key=lambda r: float(r["theta"]))
        a.loglog(f(rr, "t_bh_ms_median"), f(rr, "rms_rel_force_err"), mk + "-", ms=3, lw=.9, color=col, label=lab)
        for r in rr:
            if float(r["theta"]) in (0.3, 0.5, 1.0): a.annotate(r["theta"], (float(r["t_bh_ms_median"]), float(r["rms_rel_force_err"])), fontsize=5, xytext=(3, 3), textcoords="offset points")
    a.set(xlabel="ms per force evaluation (24 thr)", title=f"$N$ = {n}"); a.tick_params(which="minor", labelbottom=False)
ax[0].set_ylabel("rms relative force error"); ax[0].legend(fontsize=6, loc="lower left")
fg.tight_layout(); tidy(fg); fg.savefig(fig / "pareto.pdf"); plt.close(fg)

# 4. Barnes-Hut breakdown + scaling
q0 = rd(O / "bh_scaling_n_q0.csv"); q1 = rd(O / "bh_scaling_n_q1.csv"); st = rd(O / "bh_strong.csv"); wk = rd(O / "bh_weak.csv")
fg, ax = plt.subplots(1, 3, figsize=(7.2, 2.5)); n_ = f(q0, "n"); bb = f(q0, "bbox_ms"); ins = f(q0, "insert_ms"); mo = f(q0, "moments_ms"); tr = f(q0, "traverse_ms")
ax[0].stackplot(n_, ins, mo + bb, tr, labels=["tree insertion (serial)", "moments + bbox (serial)", "traversal (parallel, 24 thr)"], colors=["C3", "C1", "C0"], alpha=.85)
ax[0].set(xscale="log", yscale="log", xlabel="$N$", ylabel="ms per force evaluation", title="(a) cost breakdown, $\\theta$=0.5"); ax[0].legend(fontsize=5.5, loc="upper left")
tot = ins + mo + bb + tr + f(q0, "order_ms"); ax[0].cla(); ax[0].loglog(n_, ins, "o-", ms=3, lw=.9, color="C3", label="tree insertion (serial)"); ax[0].loglog(n_, mo + bb, "^-", ms=3, lw=.9, color="C1", label="moments + bounding box (serial)")
ax[0].loglog(n_, tr, "s-", ms=3, lw=.9, color="C0", label="traversal (24 thr)"); ax[0].loglog(n_, f(q0, "order_ms"), "v-", ms=3, lw=.9, color="C4", label="tree-order list (serial)"); ax[0].loglog(n_, tot, "k-", lw=.9, label="total")
ax[0].set(xlabel="$N$", ylabel="ms per force evaluation", title="(a) breakdown, $\\theta$=0.5"); ax[0].legend(fontsize=5.5)
th = f(st, "threads"); t1 = f(st, "total_ms_median")[0]; ax[1].plot(th, t1 / f(st, "total_ms_median"), "o-", ms=3, lw=.9, label="total"); ax[1].plot(th, f(st, "traverse_ms")[0] / f(st, "traverse_ms"), "s-", ms=3, lw=.9, label="traversal only")
ax[1].plot([1, 24], [1, 24], "k:", lw=.8, label="ideal"); ax[1].set(xlabel="threads", ylabel="speedup", title="(b) strong scaling, $N$=256000"); ax[1].legend(fontsize=6)
wth = f(wk, "threads"); ax[2].plot(wth, f(wk, "total_ms_median")[0] / f(wk, "total_ms_median"), "o-", ms=3, lw=.9, label="weak-scaling efficiency (total)"); ax[2].plot(wth, f(wk, "build_fraction"), "s-", ms=3, lw=.9, color="C3", label="serial-build fraction of time")
ax[2].set(xlabel="threads ($N$ = 16000 $\\times$ threads)", ylim=(0, 1.05), title="(c) weak scaling"); ax[2].legend(fontsize=6)
fg.tight_layout(); tidy(fg); fg.savefig(fig / "bh_breakdown.pdf"); plt.close(fg)

# 5. REBOUND head-to-head
try:
    R = rd(O / "rebound_timing.csv"); OB = rd(O / "ours_bh_vs_rebound.csv")
    fg, ax = plt.subplots(1, 2, figsize=(7.2, 2.4))
    for impl, col, lab, mk in (("basic", "C0", "REBOUND direct (1 thr)", "o"),):
        rr = [r for r in R if r["impl"] == impl and r["threads"] == "1"]; ax[0].plot(f(rr, "n"), f(rr, "ms_per_step_median"), mk + "-", ms=3, lw=.9, color=col, label=lab)
    rr = [r for r in R if r["impl"] == "tree" and abs(float(r["theta"]) - .5) < 1e-9]; ax[0].plot(f(rr, "n"), f(rr, "ms_per_step_median"), "s-", ms=3, lw=.9, color="C1", label="REBOUND tree $\\theta$=0.5 (1 thr)")
    s1 = [r for r in b if r["impl"] == "seq" and int(r["n"]) in (2000, 4000, 8000, 16000)]; ax[0].plot(f(s1, "n"), f(s1, "ms_per_step_median"), "o--", ms=3, lw=.9, color="C0", mfc="none", label="ours direct serial")
    o1 = [r for r in OB if r["threads"] == "1"]; ax[0].plot(f(o1, "n"), f(o1, "total_ms_median"), "s--", ms=3, lw=.9, color="C1", mfc="none", label="ours BH $\\theta$=0.5 (1 thr)")
    o24 = [r for r in OB if r["threads"] == "24"]; ax[0].plot(f(o24, "n"), f(o24, "total_ms_median"), "^-", ms=3, lw=.9, color="C2", label="ours BH (24 thr)")
    ax[0].set(xscale="log", yscale="log", xlabel="$N$", ylabel="ms per step", title="(a) time per step, same initial conditions"); ax[0].legend(fontsize=5.5)
    rr = sorted([r for r in R if r["impl"] == "tree" and r["n"] == "16000"], key=lambda r: float(r["theta"])); ax[1].loglog(f(rr, "ms_per_step_median"), f(rr, "rms_rel_force_err"), "s-", ms=3, lw=.9, color="C1", label="REBOUND tree")
    o1b = rd(O / "ours_bh_1thread_n16000.csv"); o1b = sorted(o1b, key=lambda r: float(r["theta"])); ax[1].loglog(f(o1b, "t_bh_ms_median"), f(o1b, "rms_rel_force_err"), "o-", ms=3, lw=.9, color="C0", label="ours BH monopole (1 thr)")
    ax[1].set(xlabel="ms per step", ylabel="rms relative force error", title="(b) accuracy vs cost, $N$=16000"); ax[1].legend(fontsize=6)
    fg.tight_layout(); tidy(fg); fg.savefig(fig / "rebound_timing.pdf"); plt.close(fg)
except FileNotFoundError as e: print("skip rebound figure:", e)

# 6. Barnes-Hut table (rms error, speedup) for report
rows = []
for n in bn:
    for q in (0, 1):
        for th_ in ("0.5", "1"):
            r = next((r for r in h if int(r["n"]) == n and int(r["quad"]) == q and abs(float(r["theta"]) - float(th_)) < 1e-9), None)
            if r: rows.append(f"{n} & {'quad' if q else 'mono'} & {th_} & {float(r['t_direct_ms']):.1f} & {float(r['t_bh_ms_median']):.1f} & {float(r['speedup_vs_direct']):.1f} & {float(r['rms_rel_force_err']):.1e} & {float(r['build_ms']) / float(r['t_bh_ms_median']) * 100:.0f}\\% ")
(rep / "tab_bh.tex").write_text(" \\\\\n".join(rows) + "\n"); print("figures ok")

# 7. appendix tables: per-core speed and REBOUND timing
pc = rd(O / "per_core.csv"); cells = []
for r in pc: cells.append(f"{r['cpu']} ({'P' if int(r['cpu']) < 8 else 'E'}): {float(r['ms_per_step_median']):.1f}")
rows = [" & ".join(cells[i:i + 6]) for i in range(0, 24, 6)]
(rep / "tab_percore.tex").write_text("\\begin{table}[H]\n\\centering\\footnotesize\n\\begin{tabular}{llllll}\n\\toprule\n" + " \\\\\n".join(rows) + " \\\\\n\\bottomrule\n\\end{tabular}\n\\caption{Single-thread time per step (ms, median of 5; performance profile) at $N=4000$ with the thread pinned to each core in turn: cpu index (core type): ms/step.}\n\\end{table}\n")
try:
    R = rd(O / "rebound_timing.csv"); OB = rd(O / "ours_bh_vs_rebound.csv"); rows = []
    for n in (2000, 4000, 8000, 16000):
        g = lambda impl, th=None: next(r for r in R if int(r["n"]) == n and r["impl"] == impl and (th is None or abs(float(r["theta"] or 0) - th) < 1e-9) and r["threads"] == "1")
        sq = next(r for r in b if int(r["n"]) == n and r["impl"] == "seq"); o1 = next(r for r in OB if int(r["n"]) == n and r["threads"] == "1"); o24 = next(r for r in OB if int(r["n"]) == n and r["threads"] == "24")
        rows.append(f"{n} & {float(g('basic')['ms_per_step_median']):.1f} & {float(sq['ms_per_step_median']):.1f} & {float(g('tree', .5)['ms_per_step_median']):.1f} & {float(o1['total_ms_median']):.1f} & {float(o24['total_ms_median']):.1f} ")
    (rep / "tab_rebound.tex").write_text("\\begin{table}[H]\n\\centering\\small\n\\begin{tabular}{rccccc}\n\\toprule\n$N$ & REBOUND direct & ours serial & REBOUND tree & ours BH 1 thr & ours BH 24 thr \\\\\n\\midrule\n" + " \\\\\n".join(rows) + " \\\\\n\\bottomrule\n\\end{tabular}\n\\caption{Time per step (ms, medians) on identical initial conditions; $\\theta=0.5$, monopole.}\n\\end{table}\n")
except Exception as e: print("rebound table skipped", e)

# 8. parallel tree build: build time vs threads, strong scaling, time vs N up to 4e6
try:
    rdq = lambda n: rd(O / n)
    fg, ax = plt.subplots(1, 3, figsize=(7.2, 2.5))
    for N, col in ((100000, "C0"), (1000000, "C3")):
        for pb, ls, mk in ((0, "--", "o"), (1, "-", "s")):
            r = rdq(f"bh_buildscale_n{N}_pb{pb}.csv"); thr = f(r, "threads"); bt = f(r, "bbox_ms") + f(r, "insert_ms") + f(r, "moments_ms")
            ax[0].loglog(thr, bt, ls, marker=mk, ms=3, lw=.9, color=col, mfc="none" if pb == 0 else col, label=f"$N$={N}, {'parallel' if pb else 'serial'} build")
    ax[0].set(xlabel="threads", ylabel="tree build time (ms)", title="(a) build time"); ax[0].legend(fontsize=5.5)
    s0 = rd(O / "bh_strong.csv"); s1 = rd(O / "bh_strong_pb1.csv"); th_ = f(s0, "threads")
    ax[1].plot(th_, f(s0, "total_ms_median")[0] / f(s0, "total_ms_median"), "o--", ms=3, lw=.9, mfc="none", label="serial build"); ax[1].plot(f(s1, "threads"), f(s0, "total_ms_median")[0] / f(s1, "total_ms_median"), "s-", ms=3, lw=.9, label="parallel build")
    ax[1].plot([1, 24], [1, 24], "k:", lw=.8, label="ideal"); ax[1].set(xlabel="threads", ylabel="speedup (whole evaluation)", title="(b) strong scaling, $N$=256000"); ax[1].legend(fontsize=6)
    a0 = rd(O / "bh_scaling_n_q0.csv") + rd(O / "bh_big_pb0.csv"); a1 = rd(O / "bh_scaling_n_q0_pb1.csv") + rd(O / "bh_big_pb1.csv")
    ax[2].loglog(f(a0, "n"), f(a0, "total_ms_median"), "o--", ms=3, lw=.9, mfc="none", label="serial build"); ax[2].loglog(f(a1, "n"), f(a1, "total_ms_median"), "s-", ms=3, lw=.9, label="parallel build")
    nn = np.array([1e5, 4e6]); ax[2].loglog(nn, 43.7 * (nn / 1e5) * np.log(nn) / np.log(1e5), ":", color="gray", label="$\\propto N\\ln N$"); ax[2].set(xlabel="$N$", ylabel="ms per evaluation (24 thr)", title="(c) up to $4\\times10^6$ particles"); ax[2].legend(fontsize=5.5)
    fg.tight_layout(); tidy(fg); fg.savefig(fig / "buildscale.pdf"); plt.close(fg)
except FileNotFoundError as e: print("skip buildscale", e)

# 9. kernel layout / precision + roofline
try:
    K = {k: rd(O / f"kernels_{k}.csv") for k in ("1P", "8P", "24")}
    pk = lambda k, name: float(next(r for r in K[k] if r["kind"] == "peak" and r["variant"] == name)["gflops"] if name != "triad_GBs" else next(r for r in K[k] if r["variant"] == name)["ms_median"])
    kr = lambda k, var, n=16000: next(r for r in K[k] if r["kind"] == "kernel" and r["variant"] == var and int(r["n"]) == n)
    vars_ = ["AoS_double", "SoA_double", "SoA_mixed_float_blocks_double_sum", "SoA_float"]; short = ["AoS\ndouble", "SoA\ndouble", "SoA mixed\n(float, dbl sum)", "SoA\nfloat"]
    fg, ax = plt.subplots(1, 3, figsize=(7.2, 2.6)); x = np.arange(4)
    for j, (k, lab) in enumerate((("1P", "1 P-core"), ("8P", "8 P-cores"), ("24", "24 threads"))): ax[0].bar(x + (j - 1) * .27, [float(kr(k, v)["gflops"]) for v in vars_], .27, label=lab)
    ax[0].set_xticks(x); ax[0].set_xticklabels(short, fontsize=5.5); ax[0].set(ylabel="GFLOP/s (20 flop/pair)", title="(a) kernel variants, $N$=16000"); ax[0].legend(fontsize=6)
    # roofline for one P-core
    p64, p32, bw = pk("1P", "fp64_fma_gflops"), pk("1P", "fp32_fma_gflops"), pk("1P", "triad_GBs"); ai = np.logspace(-2, 4, 200)
    ax[1].loglog(ai, np.minimum(bw * ai, p64), "k-", lw=1, label=f"FP64 roof ({p64:.0f} GFLOP/s)"); ax[1].loglog(ai, np.minimum(bw * ai, p32), "k--", lw=1, label=f"FP32 roof ({p32:.0f})")
    for v, mk, col in (("SoA_double", "o", "C0"), ("AoS_double", "s", "C1"), ("SoA_mixed_float_blocks_double_sum", "^", "C2"), ("SoA_float", "v", "C3")):
        bytes_per_sweep = 4 * (4 if "float" in v or "mixed" in v else 8) * 16000 + 24 * 16000; ai_k = 20 * 16000 ** 2 / bytes_per_sweep
        ax[1].plot(ai_k, float(kr("1P", v)["gflops"]), mk, color=col, ms=5, label=v.replace("_", " ").replace("blocks double sum", "")[:22])
    ax[1].set(xlabel="arithmetic intensity (flop / DRAM byte)", ylabel="GFLOP/s", title="(b) roofline, one P-core"); ax[1].legend(fontsize=4.8, loc="lower right")
    base = float(kr("1P", "SoA_double")["gflops"]); err = [float(kr("1P", v)["rms_rel_force_err_vs_double"]) for v in vars_]
    ax[2].bar(x, [float(kr("1P", v)["gflops"]) / base for v in vars_], .5, color="C4"); ax[2].set_xticks(x); ax[2].set_xticklabels(short, fontsize=5.5); ax[2].set(ylabel="speed relative to SoA double", title="(c) speed vs precision cost")
    for i, e in enumerate(err): ax[2].text(i, float(kr("1P", vars_[i])["gflops"]) / base + .05, f"err {e:.0e}" if e > 0 else "ref", ha="center", fontsize=5.5)
    fg.tight_layout(); tidy(fg); fg.savefig(fig / "roofline.pdf"); plt.close(fg)
    rows = []
    for v, nm in zip(vars_, ("AoS, double", "SoA, double", "SoA, float + dbl sums", "SoA, float")):
        r1 = kr("1P", v); peak = p32 if "float" in v or "mixed" in v else p64
        rows.append(f"{nm} & {float(r1['ms_median']):.1f} & {float(r1['gflops']):.1f} & {100 * float(r1['gflops']) / peak:.0f}\\% & {float(kr('8P', v)['gflops']):.0f} & {float(kr('24', v)['gflops']):.0f} & {float(r1['rms_rel_force_err_vs_double']):.1e} ")
    (rep / "tab_kernels.tex").write_text(" \\\\\n".join(rows) + "\n")
    (rep / "kernel_peaks.tex").write_text(f"\\newcommand{{\\pkSixtyFour}}{{{p64:.0f}}}\\newcommand{{\\pkThirtyTwo}}{{{p32:.0f}}}\\newcommand{{\\pkBW}}{{{bw:.0f}}}\n")
except (FileNotFoundError, StopIteration) as e: print("skip kernels", e)

# 10. GPU (Colab T4) vs CPU throughput
try:
    G = rd(O / "gpu_t4_colab.csv"); g64 = [r for r in G if r["variant"] == "gpu_fp64"]; g32 = [r for r in G if r["variant"] == "gpu_fp32"]
    cpu = [(float(r["n"]), float(r["gpairs_per_s"])) for r in b if r["impl"] == "omp" and r["threads"] == "24"]
    bh = rd(out / "barneshut.csv"); seen = {}
    for r in bh: seen[int(r["n"])] = float(r["t_direct_ms"])
    cpu += [(n, n * n / (ms * 1e-3) / 1e9) for n, ms in sorted(seen.items()) if n >= 64000]
    fg, ax = plt.subplots(1, 2, figsize=(7.2, 2.5))
    ax[0].loglog(f(g64, "n"), f(g64, "gpairs_per_s"), "o-", ms=3, lw=.9, label="T4 GPU, FP64"); ax[0].loglog(f(g32, "n"), f(g32, "gpairs_per_s"), "s-", ms=3, lw=.9, label="T4 GPU, FP32")
    ax[0].loglog([c[0] for c in cpu], [c[1] for c in cpu], "^-", ms=3, lw=.9, color="C3", label="laptop CPU, 24 thr, FP64")
    k = {r["variant"]: r for r in K["24"] if r["kind"] == "kernel" and int(r["n"]) == 16000}
    ax[0].plot([16000], [float(k["SoA_float"]["gpairs_per_s"])], "v", color="C4", ms=5, label="laptop CPU, 24 thr, FP32 (N=16000)")
    ax[0].set(xlabel="$N$", ylabel="Gpair interactions / s", title="(a) direct-summation throughput"); ax[0].legend(fontsize=5.5)
    cx = dict(cpu); ns = [int(r["n"]) for r in g32 if int(r["n"]) in cx]
    ax[1].semilogx(ns, [float(next(r for r in g32 if int(r["n"]) == n)["gpairs_per_s"]) / cx[n] for n in ns], "s-", ms=3, lw=.9, label="GPU FP32 / CPU FP64")
    ax[1].semilogx(ns, [float(next(r for r in g64 if int(r["n"]) == n)["gpairs_per_s"]) / cx[n] for n in ns], "o-", ms=3, lw=.9, label="GPU FP64 / CPU FP64"); ax[1].axhline(1, color="k", ls=":", lw=.8)
    ax[1].set(xlabel="$N$", ylabel="GPU throughput / CPU throughput", yscale="log", title="(b) crossover (same $N$)"); ax[1].legend(fontsize=6)
    fg.tight_layout(); tidy(fg); fg.savefig(fig / "gpu_crossover.pdf"); plt.close(fg)
    ns_all = sorted({int(r["n"]) for r in G}); rows = []
    for n in ns_all:
        a = next(r for r in g64 if int(r["n"]) == n); c = next(r for r in g32 if int(r["n"]) == n)
        cpu_ms = f"{n * n / cx[n] / 1e9 * 1e3:.2f}" if n in cx else "--"
        rows.append(f"{n} & {float(a['ms_median']):.2f} & {float(c['ms_median']):.3f} & {cpu_ms} & {float(a['gpairs_per_s']):.1f} & {float(c['gpairs_per_s']):.0f} ")
    (rep / "tab_gpu.tex").write_text(" \\\\\n".join(rows) + "\n"); print("gpu figure ok", sorted(cx)[:8])
except (FileNotFoundError, StopIteration, NameError) as e: print("skip gpu", e)

# 11. precision study
try:
    P_ = np.genfromtxt(O / "precision.csv", delimiter=",", names=True); fg, ax = plt.subplots(1, 3, figsize=(7.2, 2.4)); t_ = P_["time"]
    for k, lab, ls in (("double", "double", "-"), ("mixed", "mixed (float forces)", "--"), ("float", "float", ":")): ax[0].semilogy(t_[1:], np.abs(P_["dE_" + k])[1:] + 1e-12, ls, lw=1, label=lab)
    ax[0].set(xlabel="$t$", ylabel="$|E-E_0|/|E_0|$", title="(a) energy error"); ax[0].legend(fontsize=6)
    for k, lab, ls in (("double", "double", "-"), ("mixed", "mixed", "--"), ("float", "float", ":")): ax[1].plot(t_, P_["sep_" + k], ls, lw=1, label=lab)
    ax[1].set(xlabel="$t$", ylabel="separation of central masses", title="(b) bulk observable"); ax[1].legend(fontsize=6)
    ax[2].semilogy(t_[1:], P_["pos_rms_diff_mixed_vs_double"][1:], "--", lw=1, label="mixed vs double"); ax[2].semilogy(t_[1:], P_["pos_rms_diff_float_vs_double"][1:], ":", lw=1, label="float vs double"); ax[2].axhline(0.1, color="gray", lw=.6)
    ax[2].set(xlabel="$t$", ylabel="rms position difference", title="(c) trajectory divergence"); ax[2].legend(fontsize=6)
    fg.tight_layout(); tidy(fg); fg.savefig(fig / "precision.pdf"); plt.close(fg)
except FileNotFoundError as e: print("skip precision", e)
