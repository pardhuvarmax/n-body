#!/usr/bin/env python3
"""Analysis of the physics experiments (energy drift vs theta, two-body relaxation vs N, dynamical friction vs Chandrasekhar,
merger parameter sweep). Reads data/exp/*, writes output/exp/*.csv|txt and docs/paper/figures/*.pdf."""
import csv, glob, math, pathlib, sys, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
root = pathlib.Path(__file__).resolve().parent.parent; D = root / "data/exp"; O = root / "output/exp"; F = root / "docs/paper/figures"
O.mkdir(parents=True, exist_ok=True); F.mkdir(parents=True, exist_ok=True)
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
what = sys.argv[1:] or ["drift", "relax", "df", "sweep", "resolution"]
def tab(p): return np.genfromtxt(p, delimiter=",", names=True)

# ---------------------------------------------------------------- drift vs theta (mean +- std over seeds)
if "drift" in what:
    cfgs = [("direct", None, None, "drift_direct")] + [("bh", q, th, f"drift_bh_q{q}_th{th}") for q in (0, 1) for th in ("0.3", "0.5", "0.7", "1.0")]
    rows = ["method,quad,theta,seeds,max_abs_dE_rel_mean,max_abs_dE_rel_std,final_pmag_mean,final_pmag_std"]; fg, ax = plt.subplots(1, 2, figsize=(7.2, 2.5)); stats = {}
    for name, q, th, base in cfgs:
        runs = [D / base] + sorted(D.glob(base + "_s[0-9]*"))
        ds = [tab(r / "diagnostics.csv") for r in runs if (r / "diagnostics.csv").exists()]
        if not ds: continue
        mx = np.array([np.abs(d["dE_rel"]).max() for d in ds]); pm = np.array([d["pmag"][-1] for d in ds]); sd = lambda v: v.std(ddof=1) if len(v) > 1 else float("nan")
        stats[(q, th)] = (mx.mean(), sd(mx), pm.mean(), sd(pm), len(ds))
        rows.append(f"{name},{'' if q is None else q},{'' if th is None else th},{len(ds)},{mx.mean():.4e},{sd(mx):.2e},{pm.mean():.4e},{sd(pm):.2e}")
        lab = "direct" if q is None else f"BH {'quad' if q else 'mono'} $\\theta$={th}"
        d = ds[0]; ax[0].plot(d["time"], np.abs(d["dE_rel"]) + 1e-12, "-" if q in (None, 0) else "--", lw=1, label=lab)
    ax[0].set_yscale("log"); ax[0].set(xlabel="$t$", ylabel="$|E-E_0|/|E_0|$", title="(a) energy error (first seed)"); ax[0].legend(fontsize=5.5, ncol=2)
    for q, mk, lab in ((0, "o", "monopole"), (1, "s", "quadrupole")):
        pts = sorted([(float(th), *stats[(q, th)]) for (qq, th) in stats if qq == q])
        if pts:
            th_ = [p[0] for p in pts]; ax[1].errorbar(th_, [p[1] for p in pts], yerr=[0 if np.isnan(p[2]) else p[2] for p in pts], fmt=mk + "-", ms=3, capsize=2, lw=.9, label=f"max $|\\Delta E/E_0|$, {lab}")
            ax[1].errorbar(th_, [p[3] for p in pts], yerr=[0 if np.isnan(p[4]) else p[4] for p in pts], fmt=mk + ":", ms=3, mfc="none", capsize=2, lw=.9, label=f"final $|\\mathbf{{P}}|$, {lab}")
    if (None, None) in stats: ax[1].axhline(stats[(None, None)][0], color="k", ls="--", lw=.8, label="direct: max $|\\Delta E/E_0|$")
    ax[1].set(xscale="log", yscale="log", xlabel="opening angle $\\theta$", title="(b) drift vs $\\theta$ (mean $\\pm$ s.d.)"); ax[1].legend(fontsize=5.5)
    fg.tight_layout(); tidy(fg); fg.savefig(F / "drift_theta.pdf"); plt.close(fg); (O / "drift_vs_theta.csv").write_text("\n".join(rows) + "\n"); print("\n".join(rows))

# ---------------------------------------------------------------- two-body relaxation vs N
if "relax" in what:
    ns = sorted({int(p.name.split("_")[1]) for p in D.glob("relax_*_*")}); res = []; fg, ax = plt.subplots(1, 3, figsize=(7.2, 2.4))
    for n in ns:
        sims = [tab(p / "track.csv") for p in sorted(D.glob(f"relax_{n}_*"))]; t = sims[0]["time"]; de2 = np.mean([s["relax_de2"] for s in sims], axis=0)
        ax[0].loglog(t[1:], de2[1:], label=f"$N$={n}", lw=1)
        sel = t >= 5.0; A = np.vstack([t[sel], np.ones(sel.sum())]).T; slope, icpt = np.linalg.lstsq(A, de2[sel], rcond=None)[0]
        per = [np.polyfit(t[sel], s["relax_de2"][sel], 1)[0] for s in sims]
        res.append((n, len(sims), slope, np.std(per, ddof=1) / math.sqrt(len(per)) if len(per) > 1 else float("nan")))
    ax[0].set(xlabel="$t$", ylabel="$\\langle(\\Delta\\varepsilon)^2\\rangle$", title="(a) energy diffusion"); ax[0].legend(fontsize=5.5)
    Ns = np.array([r[0] for r in res], float); S = np.array([r[2] for r in res]); E = np.array([r[3] for r in res])
    lam = np.log(0.11 * Ns); w = 1 / E ** 2
    k = np.sum(w * S * lam / Ns) / np.sum(w * (lam / Ns) ** 2); k1 = np.sum(w * S / Ns) / np.sum(w / Ns ** 2)  # weighted one-parameter fits
    chi_l = np.sum(w * (S - k * lam / Ns) ** 2); chi_1 = np.sum(w * (S - k1 / Ns) ** 2)
    p = np.polyfit(np.log(Ns), np.log(S), 1)
    ax[1].errorbar(Ns, S, yerr=E, fmt="o", ms=3, capsize=2, label="measured"); xs = np.logspace(np.log10(Ns.min()), np.log10(Ns.max()), 50)
    ax[1].loglog(xs, k1 / xs, "k-", lw=.9, label="$c/N$ (fixed $\\ln\\Lambda$)"); ax[1].loglog(xs, k * np.log(0.11 * xs) / xs, "C3--", lw=.9, label="$c\\,\\ln(0.11N)/N$")
    ax[1].set(xlabel="$N$", ylabel="$d\\langle(\\Delta\\varepsilon)^2\\rangle/dt$", title=f"(b) rate vs $N$ (fit: $N^{{{p[0]:.2f}}}$)"); ax[1].legend(fontsize=6)
    ax[2].errorbar(Ns, S * Ns, yerr=E * Ns, fmt="o", ms=3, capsize=2); ax[2].axhline(k1, color="k", lw=.8); ax[2].set_xscale("log"); ax[2].set(xlabel="$N$", ylabel="rate $\\times N$", title="(c) rate$\\times N$ is flat")
    fg.tight_layout(); tidy(fg); fg.savefig(F / "relaxation.pdf"); plt.close(fg)
    rows = ["n,seeds,diffusion_rate,stderr"] + [f"{n},{ns_},{s:.5e},{e:.2e}" for n, ns_, s, e in res]
    (O / "relaxation.csv").write_text("\n".join(rows) + f"\n# power-law exponent {p[0]:.3f}; weighted fits: c/N chi2={chi_1:.1f} (c={k1:.4e}); c*ln(0.11N)/N chi2={chi_l:.1f} (c={k:.4e}); 6 dof\n"); print("\n".join(rows)); print(f"exponent {p[0]:.3f}; chi2 1/N {chi_1:.1f}, ln-form {chi_l:.1f}")

# ---------------------------------------------------------------- dynamical friction vs Chandrasekhar
def chandra(ms, lnL, r0, vc0, t_end, dt=0.002, M=1.0, a=1.0):
    """Satellite orbit in the static analytic Plummer potential plus Chandrasekhar drag. Returns t, r."""
    def acc(x, v):
        r = np.linalg.norm(x); g = -M * x / (r * r + a * a) ** 1.5
        rho = 3 * M / (4 * math.pi * a ** 3) * (1 + r * r / a ** 2) ** -2.5; sig2 = M / (6 * math.sqrt(r * r + a * a)); vv = np.linalg.norm(v)
        X = vv / math.sqrt(2 * sig2); fac = math.erf(X) - 2 * X / math.sqrt(math.pi) * math.exp(-X * X)
        return g - 4 * math.pi * ms * rho * lnL * fac / vv ** 3 * v
    x = np.array([r0, 0, 0.]); v = np.array([0, vc0, 0.]); T = []; R = []
    for k in range(int(t_end / dt) + 1):
        T.append(k * dt); R.append(np.linalg.norm(x))
        k1x, k1v = v, acc(x, v); k2x, k2v = v + .5 * dt * k1v, acc(x + .5 * dt * k1x, v + .5 * dt * k1v)
        k3x, k3v = v + .5 * dt * k2v, acc(x + .5 * dt * k2x, v + .5 * dt * k2v); k4x, k4v = v + dt * k3v, acc(x + dt * k3x, v + dt * k3v)
        x = x + dt / 6 * (k1x + 2 * k2x + 2 * k3x + k4x); v = v + dt / 6 * (k1v + 2 * k2v + 2 * k3v + k4v)
        if R[-1] < 0.02: break
    return np.array(T), np.array(R)

if "df" in what:
    ms = float(sys.argv[sys.argv.index("--ms") + 1]) if "--ms" in sys.argv else 0.005; r0 = float(sys.argv[sys.argv.index("--r0") + 1]) if "--r0" in sys.argv else 1.0
    Menc = r0 ** 3 / (r0 * r0 + 1) ** 1.5; vc0 = math.sqrt(Menc / r0)
    def radius(p): d = tab(p / "track.csv"); return d["time"], np.sqrt(d["x0"] ** 2 + d["y0"] ** 2 + d["z0"] ** 2)
    groups = {n: [p for p in [D / f"df_bh_{n}"] + sorted(D.glob(f"df_bh_{n}_s[0-9]*")) if (p / "track.csv").exists()] for n in (10000, 50000, 100000)}
    fg, ax = plt.subplots(1, 2, figsize=(7.2, 2.6)); rows = ["run,seeds,r_at_T_mean,r_at_T_std,fit_lnLambda,rms_dev_r_over_a"]; best = None; fit_per_seed = {}
    for k, (n, runs) in enumerate(groups.items()):
        if not runs: continue
        rr = [radius(p) for p in runs]; t = rr[0][0]; R = np.array([r[1] for r in rr]); mean = R.mean(0)
        for j, r in enumerate(R): ax[0].plot(t, r, lw=.5, color=f"C{k}", alpha=.35)
        ax[0].plot(t, mean, lw=1.3, color=f"C{k}", label=f"BH quad $N_h$={n} ({len(runs)} seeds, mean)")
        sd = R[:, -1].std(ddof=1) if len(R) > 1 else float("nan"); lb = None
        if n >= 50000:  # fit the single Coulomb logarithm to each seed and to the mean
            def fit(y): return min(((l, np.sqrt(np.mean((np.interp(t, *chandra(ms, l, r0, vc0, t[-1], 0.005)) - y) ** 2))) for l in np.arange(0.5, 6.01, 0.25)), key=lambda x: x[1])
            lb = fit(mean); fit_per_seed[n] = [fit(y)[0] for y in R]
            if n == 100000: best = lb
        rows.append(f"BH quad N={n},{len(runs)},{R[:, -1].mean():.3f},{sd:.3f},{'' if lb is None else lb[0]},{'' if lb is None else round(lb[1], 4)}")
    dp = D / "df_direct_10000"
    if (dp / "track.csv").exists(): t, r = radius(dp); ax[0].plot(t, r, "k-", lw=.7, alpha=.6, label="direct $N_h$=10000"); rows.append(f"direct N=10000,1,{r[-1]:.3f},,,")
    if best:
        T, Rc = chandra(ms, best[0], r0, vc0, 40.0, 0.005); ax[0].plot(T, Rc, "k--", lw=1.2, label=f"Chandrasekhar, fitted $\\ln\\Lambda$={best[0]:.2f}")
        apr = math.log(r0 / max(ms / vc0 ** 2, 0.05)); T2, R2 = chandra(ms, apr, r0, vc0, 40.0, 0.005); ax[0].plot(T2, R2, "k:", lw=1.0, label=f"a-priori $\\ln\\Lambda$={apr:.2f}")
        rows.append(f"chandrasekhar_fit,,,,{best[0]:.2f},{best[1]:.4f}"); rows.append(f"chandrasekhar_apriori,,,,{apr:.2f},")
    for n, v in fit_per_seed.items(): rows.append(f"per-seed fitted lnLambda N={n},{len(v)},,,{';'.join(f'{x:.2f}' for x in v)},")
    ax[0].set(xlabel="$t$", ylabel="satellite radius $r/a$", title=f"(a) orbital decay, $m_s/M$={ms}"); ax[0].legend(fontsize=5); ax[0].set_ylim(0, None)
    for k, (n, runs) in enumerate(groups.items()):
        for p in runs:
            if (p / "diagnostics.csv").exists(): d = tab(p / "diagnostics.csv"); ax[1].semilogy(d["time"], np.abs(d["dE_rel"]) + 1e-12, lw=.6, color=f"C{k}", alpha=.6, label=f"$N_h$={n}" if p == runs[0] else None)
    ax[1].set(xlabel="$t$", ylabel="$|E-E_0|/|E_0|$", title="(b) energy error of the runs"); ax[1].legend(fontsize=5.5)
    fg.tight_layout(); tidy(fg); fg.savefig(F / "dynfric.pdf"); plt.close(fg); (O / "dynfric.csv").write_text("\n".join(rows) + "\n"); print("\n".join(rows))

# ---------------------------------------------------------------- merger parameter sweep (mean +- s.d. over seeds) and resolution study
def softened_potential(P, M, eps=0.05, chunk=1000):
    phi = np.zeros(len(M))
    for i in range(0, len(M), chunk):
        d = P[i:i + chunk, None, :] - P[None, :, :]; r = np.sqrt((d ** 2).sum(2) + eps ** 2); phi[i:i + chunk] = -(M[None, :] / r).sum(1)
        phi[i:i + chunk] += M[i:i + chunk] / eps  # remove self term
    return phi

def analyse_run(p):
    tr = tab(p / "track.csv"); t = tr["time"]; sep = np.sqrt((tr["x0"] - tr["x1"]) ** 2 + (tr["y0"] - tr["y1"]) ** 2 + (tr["z0"] - tr["z1"]) ** 2)
    kp = int(np.argmin(sep[: len(sep) // 2 + 1]))  # pericentre: minimum bulge separation in the first half of the run
    f = tab(p / "final.csv"); P = np.c_[f["x"], f["y"], f["z"]]; V = np.c_[f["vx"], f["vy"], f["vz"]]; M = f["m"]; gal = f["gal"].astype(int); comp = f["comp"].astype(int)
    E = 0.5 * (V ** 2).sum(1) + softened_potential(P, M); base = comp != 2; unb = float((E[base] > 0).mean()); r90 = []
    for g in (0, 1):
        ib = np.where((gal == g) & (comp == 0))[0][0]; sel = (gal == g) & (comp == 1); r90.append(np.percentile(np.linalg.norm(P[sel] - P[ib], axis=1), 90))
    merged = sep[-1] < 1.5; ba = ca = float("nan")
    if merged:
        sel = base & (np.linalg.norm(P - P[comp == 0].mean(0), axis=1) < 6.0); X = P[sel] - np.average(P[sel], axis=0, weights=M[sel]); I = (X.T * M[sel]) @ X / M[sel].sum()
        w = np.sqrt(np.sort(np.linalg.eigvalsh(I))[::-1]); ba, ca = w[1] / w[0], w[2] / w[0]
    return dict(t=t, sep=sep, P=P, gal=gal, comp=comp, r_peri=sep[kp], t_peri=t[kp], sep_end=sep[-1], merged=float(merged), unb=unb, r90_1=r90[0], r90_2=r90[1], c_a=ca, b_a=ba)

KEYS = ["r_peri", "sep_end", "unb", "r90_1", "r90_2"]
def ms_(v): v = np.array(v, float); return v.mean(), (v.std(ddof=1) if len(v) > 1 else float("nan"))
if "sweep" in what or "resolution" in what:
    import re
    runs = {}
    for p in sorted(D.glob("sweep_*")):
        if not p.is_dir() or not (p / "final.csv").exists(): continue
        m = re.match(r"^sweep_(.+?)(?:_s(\d+))?(?:_n(\d+))?$", p.name); name, seed, n = m.group(1), int(m.group(2) or 12345), int(m.group(3) or 8000)
        runs[(name, seed, n)] = analyse_run(p)
    names = ["spin_pp", "spin_pr", "spin_rr", "spin_pperp", "q_0.5", "q_0.25", "q_0.1", "rp_2", "rp_8", "rp_12"]

if "sweep" in what:
    rows = ["name,seeds,r_peri_mean,r_peri_sd,sep_end_mean,sep_end_sd,merged_runs,unbound_mean,unbound_sd,r90_gal1_mean,r90_gal1_sd,r90_gal2_mean,r90_gal2_sd,remnant_c_over_a,remnant_b_over_a"]
    for nm in names:
        rs = [v for (a, s, n), v in runs.items() if a == nm and n == 8000]
        if not rs: continue
        st = {k: ms_([r[k] for r in rs]) for k in KEYS}; mg = [r for r in rs if r["merged"]]
        ca = np.mean([r["c_a"] for r in mg]) if mg else float("nan"); ba = np.mean([r["b_a"] for r in mg]) if mg else float("nan")
        rows.append(f"{nm},{len(rs)}," + ",".join(f"{st[k][0]:.3f},{st[k][1]:.3f}" if k != "unb" else f"{st[k][0]:.4f},{st[k][1]:.4f}" for k in ("r_peri", "sep_end")) + f",{len(mg)}," + ",".join(f"{st[k][0]:.4f},{st[k][1]:.4f}" if k == "unb" else f"{st[k][0]:.2f},{st[k][1]:.2f}" for k in ("unb", "r90_1", "r90_2")) + f",{ca:.2f},{ba:.2f}")
    (O / "merger_sweep.csv").write_text("\n".join(rows) + "\n"); print("\n".join(rows))
    lab = {"spin_pp": "pro--pro, $q$=1", "spin_pr": "pro--retro, $q$=1", "spin_rr": "retro--retro, $q$=1", "spin_pperp": "pro--polar, $q$=1", "q_0.5": "$q$=0.5", "q_0.25": "$q$=0.25", "q_0.1": "$q$=0.1", "rp_2": "$r_p$=2 ($q$=0.5)", "rp_8": "$r_p$=8 ($q$=0.5)", "rp_12": "$r_p$=12 ($q$=0.5)"}
    tex = []
    pm = lambda m, s, f: f"{m:{f}}" + (f"$\\pm${s:{f}}" if not np.isnan(s) else "")
    for r in rows[1:]:
        c = r.split(","); nm = c[0]
        tex.append(f"{lab[nm]} & {pm(float(c[2]), float(c[3]), '.1f')} & {pm(float(c[4]), float(c[5]), '.1f')} & {c[6]}/{c[1]} & {pm(100 * float(c[7]), 100 * float(c[8]), '.1f')}\\% & {pm(float(c[9]), float(c[10]), '.1f')} & {pm(float(c[11]), float(c[12]), '.1f')} ")
    (root / "docs/paper/tab_sweep.tex").write_text(" \\\\\n".join(tex) + "\n")
    groups = (("(a) spin ($q$=1, $r_p$=4)", [("spin_pp", "pro-pro"), ("spin_pr", "pro-retro"), ("spin_rr", "retro-retro"), ("spin_pperp", "pro-polar")]),
              ("(b) mass ratio ($r_p$=4)", [("spin_pp", "$q$=1"), ("q_0.5", "0.5"), ("q_0.25", "0.25"), ("q_0.1", "0.1")]),
              ("(c) pericentre ($q$=0.5)", [("rp_2", "$r_p$=2"), ("q_0.5", "4"), ("rp_8", "8"), ("rp_12", "12")]))
    fg, ax = plt.subplots(1, 3, figsize=(7.2, 2.3), sharey=True)
    for a, (tt, nms) in zip(ax, groups):
        for k, (nm, lb) in enumerate(nms):
            for (aa, s, n), v in runs.items():
                if aa == nm and n == 8000: a.plot(v["t"], v["sep"], lw=1 if s == 12345 else .5, alpha=1 if s == 12345 else .35, color=f"C{k}", label=lb if s == 12345 else None)
        a.set_title(tt, fontsize=7.5); a.set(xlabel="$t$"); a.legend(fontsize=6); a.set_yscale("log")
    ax[0].set_ylabel("bulge separation"); fg.tight_layout(); tidy(fg); fg.savefig(F / "sweep_sep.pdf"); plt.close(fg)
    fg, ax = plt.subplots(2, 5, figsize=(7.2, 4.0))
    for a, nm in zip(ax.ravel(), names):
        v = runs.get((nm, 12345, 8000))
        if v is None: continue
        P, gal, comp = v["P"], v["gal"], v["comp"]; b = comp != 2
        for g, c in ((0, "#1f77b4"), (1, "#d62728")): s = b & (gal == g); a.plot(P[s, 0], P[s, 1], ".", ms=1.1, color=c, alpha=.7)
        a.set_xlim(-25, 25); a.set_ylim(-25, 25); a.set_aspect("equal"); a.set_xticks([]); a.set_yticks([]); a.set_title(nm.replace("_", " "), fontsize=6.5, pad=2); a.grid(False)
    fg.tight_layout(pad=.3); tidy(fg); fg.savefig(F / "sweep_final.png", dpi=300); plt.close(fg)

if "resolution" in what:
    byn = {}
    for (a_, s, n), v in runs.items():
        if a_ == "spin_pp": byn.setdefault(n, []).append(v)
    rows = ["n,seeds,r_peri_mean,r_peri_sd,sep_end_mean,sep_end_sd,merged_runs,unbound_mean,unbound_sd,r90_gal1_mean,r90_gal1_sd,r90_gal2_mean,r90_gal2_sd"]; tex = []
    pm = lambda m, sd, f: f"{m:{f}}" + (f"$\\pm${sd:{f}}" if not np.isnan(sd) else "")
    for n in sorted(byn):
        rs = byn[n]; st = {k: ms_([r[k] for r in rs]) for k in KEYS}; mg = int(sum(r["merged"] for r in rs))
        rows.append(f"{n},{len(rs)},{st['r_peri'][0]:.2f},{st['r_peri'][1]:.2f},{st['sep_end'][0]:.2f},{st['sep_end'][1]:.2f},{mg},{st['unb'][0]:.4f},{st['unb'][1]:.4f},{st['r90_1'][0]:.2f},{st['r90_1'][1]:.2f},{st['r90_2'][0]:.2f},{st['r90_2'][1]:.2f}")
        tex.append(f"{n} & {len(rs)} & {pm(st['r_peri'][0], st['r_peri'][1], '.1f')} & {mg}/{len(rs)} & {pm(100 * st['unb'][0], 100 * st['unb'][1], '.1f')}\\% & {pm(st['r90_1'][0], st['r90_1'][1], '.1f')} & {pm(st['r90_2'][0], st['r90_2'][1], '.1f')} ")
    (O / "resolution.csv").write_text("\n".join(rows) + "\n"); print("\n".join(rows))
    (root / "docs/paper/tab_resolution.tex").write_text(" \\\\\n".join(tex) + "\n")
    fg, ax = plt.subplots(1, 3, figsize=(7.2, 2.3)); ns_ = sorted(byn)
    sdv = lambda k, i: [ms_([r[i] for r in byn[n]])[1] if len(byn[n]) > 1 else 0 for n in ns_]; mnv = lambda i: [ms_([r[i] for r in byn[n]])[0] for n in ns_]
    ax[0].errorbar(ns_, [100 * x for x in mnv("unb")], yerr=[100 * x for x in sdv(0, "unb")], fmt="o-", ms=3, capsize=2, lw=.9); ax[0].set(xscale="log", xlabel="$N$", ylabel="unbound baryons (%)", title="(a) unbound fraction")
    ax[1].errorbar(ns_, mnv("r90_1"), yerr=sdv(0, "r90_1"), fmt="o-", ms=3, capsize=2, lw=.9, label="galaxy 1"); ax[1].errorbar(ns_, mnv("r90_2"), yerr=sdv(0, "r90_2"), fmt="s-", ms=3, capsize=2, lw=.9, label="galaxy 2"); ax[1].set(xscale="log", xlabel="$N$", ylabel="$r_{90}$", title="(b) disk extent (mean $\\pm$ s.d.)"); ax[1].legend(fontsize=6)
    for k, n in enumerate(ns_):
        for j, v in enumerate(byn[n]): ax[2].plot(v["t"], v["sep"], lw=1 if j == 0 else .5, alpha=1 if j == 0 else .4, color=f"C{k}", label=f"$N$={n}" if j == 0 else None)
    ax[2].set(xlabel="$t$", ylabel="bulge separation", yscale="log", title="(c) separation"); ax[2].legend(fontsize=5.5)
    fg.tight_layout(); tidy(fg); fg.savefig(F / "resolution.pdf"); plt.close(fg)
