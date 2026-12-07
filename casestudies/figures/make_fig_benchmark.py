"""Benchmark figure (synthetic data with known truth) and step-test calibration figure, unde article draft.
Usage: python3 make_fig_benchmark.py BENCH_DIR OUT_DIR [EVLS_SIGMA_CSV] [STEPS_CSV]
BENCH_DIR holds index.csv, profiles.csv, contrib.csv (exported from benchmark.rds)."""
import sys, os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

B, OUT = sys.argv[1], sys.argv[2]
EVLS = sys.argv[3] if len(sys.argv) > 3 and sys.argv[3] != "-" else None
STEPS = sys.argv[4] if len(sys.argv) > 4 else None
os.makedirs(OUT, exist_ok=True)
S1, S2, S3, S4, S5 = "#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 8.5, "axes.labelsize": 8,
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.6, "legend.frameon": False, "legend.fontsize": 8, "savefig.dpi": 300,
})
SRC = {"Traffic": "traffic", "BiomassBurning": "biomass burning", "SecondarySulfate": "secondary sulfate",
       "CrustalDust": "crustal dust", "MarineIndustrial": "marine/industrial"}
SCEN = ["base", "dilution", "drift", "dilution+drift"]


def save(fig, name):
    fig.savefig(f"{OUT}/{name}.png", bbox_inches="tight"); fig.savefig(f"{OUT}/{name}.pdf", bbox_inches="tight"); plt.close(fig)


def jitter(n, w=0.18, seed=1):
    return np.random.default_rng(seed).uniform(-w, w, n)


ncol = 4 if EVLS else 3
if ncol == 4:
    fig, axes = plt.subplots(2, 2, figsize=(7.0, 5.9), gridspec_kw=dict(wspace=0.75, hspace=0.55))
    axes = axes.ravel()
else:
    fig, axes = plt.subplots(1, ncol, figsize=(7.6, 3.0), gridspec_kw=dict(wspace=0.75))

# a  composite index
a = axes[0]
ix = pd.read_csv(f"{B}/index.csv")
for c, sc in zip((S1, S2, S3, S4), SCEN):
    d = ix[ix.scenario == sc]
    for _, g in d.groupby("seed"):
        a.plot(g.factors, g.I, color=c, lw=0.5, alpha=0.25)
    m = d.groupby("factors").I.median()
    a.plot(m.index, m.values, color=c, lw=1.8, marker="o", ms=3, label=sc)
a.axvline(5, color=INK2, lw=0.8, ls=(0, (3, 2)))

a.set_xlabel("number of factors"); a.set_ylabel("composite index I(p)")
a.set_xticks(sorted(ix.factors.unique()))
a.set_title("a  Number of factors", loc="left")
sel = pd.read_csv(f"{B}/selection.csv")
a.set_title(f"a  Factors: 5 chosen in {int((sel.selected == 5).sum())}/{len(sel)}", loc="left")
a.legend(loc="lower center", fontsize=8)


# b  profile recovery, PMF
b = axes[1]
pr = pd.read_csv(f"{B}/profiles.csv"); pr = pr[pr.method == "PMF"]
order = list(SRC)
for k, s in enumerate(order):
    d = pr[pr.source == s]
    b.scatter(d.SID, k + jitter(len(d), seed=k), s=6, color=S1, alpha=0.5, lw=0)
    b.scatter(d.PD, k + jitter(len(d), seed=k + 9), s=6, color=S2, alpha=0.5, lw=0)
b.axvline(1, color=S1, lw=0.8, ls=(0, (3, 2))); b.axvline(0.4, color=S2, lw=0.8, ls=(0, (3, 2)))
b.set_yticks(range(len(order))); b.set_yticklabels([SRC[s] for s in order])
b.set_xlim(0, 1.1); b.set_xlabel("SID (blue), PD (orange)\nlines: JRC acceptance limits")
acc = 100 * ((pr.SID < 1) & (pr.PD < 0.4)).mean()
b.set_title(f"b  Profiles: {acc:.0f}% accepted", loc="left")

# c  dilution-free contributions
c = axes[2]
co = pd.read_csv(f"{B}/contrib.csv")
co = co[(co.truth == "emission") & (co.scenario.isin(["dilution", "dilution+drift"]))]
meth = [("PMF", "PMF", S2), ("DN-PMF (VC error 30%)", "DN\n±30%\nVC", S3), ("DN-PMF (VC true)", "DN\ntrue\nVC", S1)]
for k, (m, lab, col) in enumerate(meth):
    v = co[co.method == m].nrmse_pct.values
    c.scatter(k + jitter(len(v)), v, s=6, color=col, alpha=0.45, lw=0)
    c.hlines(np.median(v), k - 0.3, k + 0.3, color=INK, lw=1.6)
    c.text(k + 0.32, np.median(v), f"{np.median(v):.0f}", va="center", fontsize=8, color=INK)
c.set_xticks(range(len(meth))); c.set_xticklabels([m[1] for m in meth], fontsize=8)
c.set_yscale("log"); c.set_ylabel("nRMSE of dilution-free\ncontributions (%)")
c.set_yticks([20, 50, 100, 200, 400]); c.set_yticklabels(["20", "50", "100", "200", "400"])
c.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
c.set_title("c  Removing dilution", loc="left")

# d  EVLS coverage
if EVLS:
    d = axes[3]
    ev = pd.read_csv(EVLS)
    d.text(0.5, 0.5, "EVLS", transform=d.transAxes)
    for k, (sg, lab, col) in enumerate((("DISP (dQ)", "DISP, dQ", S2), ("DISP (half)", "DISP, half (default)", S1))):
        e = ev[ev.sigma == sg]
        for lev, colname in ((0, "coverage_1sd"), (1, "coverage_2sd")):
            xx = lev + (k - 0.5) * 0.3
            d.scatter(xx + jitter(len(e), 0.06, seed=lev + 3 * k), e[colname], s=5, color=col, alpha=0.4, lw=0,
                      label=lab if lev == 0 else None)
            d.hlines(e[colname].median(), xx - 0.12, xx + 0.12, color=INK, lw=1.4)
    d.texts[0].remove()
    d.axhline(68.3, color=INK2, lw=0.8, ls=(0, (3, 2))); d.axhline(95.4, color=INK2, lw=0.8, ls=(0, (3, 2)))
    d.set_xticks([0, 1]); d.set_xticklabels(["±1 SD\n(68%)", "±2 SD\n(95%)"]); d.set_ylim(0, 100)
    d.set_ylabel("coverage of the true contributions (%)"); d.legend(loc="lower right", markerscale=2.5)
    d.set_title("d  Uncertainty intervals", loc="left")
save(fig, "figS_benchmark")

# step-test calibration
if STEPS and os.path.exists(STEPS):
    st = pd.read_csv(STEPS)
    shapes = ["flat", "linear", "curved", "late"]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.8), gridspec_kw=dict(wspace=0.35))
    a, b = axes
    x = np.arange(len(shapes))
    for k, (step, col) in enumerate(((0, S1), (0.2, S3), (0.4, S2))):
        d = st[st.step == step]
        r = d.groupby("shape").apply(lambda g: 100 * (g.p_placebo < 0.05).mean()).reindex(shapes)
        rm = d.groupby("shape").apply(lambda g: 100 * (g.p_model < 0.05).mean()).reindex(shapes)
        a.plot(x + (k - 1) * 0.08, r.values, "o", color=col, ms=5, label=f"true step {100 * step:+.0f}%")
        a.plot(x + (k - 1) * 0.08, rm.values, "o", mfc="white", color=col, ms=5)
    a.axhline(5, color=INK2, lw=0.8, ls=(0, (3, 2)))
    a.set_xticks(x); a.set_xticklabels(shapes); a.set_ylabel("series with p < 0.05 (%)")
    a.set_ylim(0, 100)
    a.set_title("a  Detection (filled: permutation p; open: model p)", loc="left"); a.legend(loc="upper left")
    for k, (step, col) in enumerate(((0, S1), (0.2, S3), (0.4, S2))):
        d = st[st.step == step]
        for j, sh in enumerate(shapes):
            v = d[d["shape"] == sh].est.values
            b.scatter(j + (k - 1) * 0.25 + jitter(len(v), 0.07), v, s=4, color=col, alpha=0.4, lw=0)
            b.hlines(np.median(v), j + (k - 1) * 0.25 - 0.1, j + (k - 1) * 0.25 + 0.1, color=INK, lw=1.4)
        b.axhline(100 * step, color=col, lw=0.8, ls=(0, (3, 2)))
    b.set_xticks(x); b.set_xticklabels(shapes); b.set_ylabel("estimated step (%)")
    b.set_title("b  Estimated step (lines: true value)", loc="left")
    save(fig, "figS_step_calibration")
print("ok")
