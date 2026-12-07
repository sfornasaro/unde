"""Figure 2 of the ACA manuscript: validation on synthetic data.
Usage: python3 make_fig2_validation.py BENCH_DIR EVLS_CSV STEPS_SUMMARY_CSV OUT_DIR
(a) composite index by scenario; (b) coverage of EVLS intervals; (c) false positives of the step test;
(d) detection of true steps."""
import sys, os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

B, EVLS, STEPS, OUT = sys.argv[1:5]
os.makedirs(OUT, exist_ok=True)
S1, S2, S3, S4 = "#2a78d6", "#eb6834", "#1baf7a", "#eda100"
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 8.5, "axes.labelsize": 8,
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.6, "legend.frameon": False, "legend.fontsize": 8})
SCEN = ["base", "dilution", "drift", "dilution+drift"]
SHAPES = [("flat", "flat"), ("linear", "linear\ndecline"), ("curved", "levelling\noff"),
          ("late", "decline\nafter break")]


def jitter(n, w, seed):
    return np.random.default_rng(seed).uniform(-w, w, n)


fig, ax = plt.subplots(2, 2, figsize=(7.0, 5.8), gridspec_kw=dict(wspace=0.32, hspace=0.62))
a, b, c, d = ax.ravel()

# a  composite index
ix = pd.read_csv(f"{B}/index.csv")
sel = pd.read_csv(f"{B}/selection.csv")
for col, sc in zip((S1, S2, S3, S4), SCEN):
    s = ix[ix.scenario == sc]
    for _, g in s.groupby("seed"):
        a.plot(g.factors, g.I, color=col, lw=0.5, alpha=0.25)
    m = s.groupby("factors").I.median()
    a.plot(m.index, m.values, color=col, lw=1.8, marker="o", ms=3, label=sc)
a.axvline(5, color=INK2, lw=0.8, ls=(0, (3, 2)))
a.set_xticks(sorted(ix.factors.unique()))
a.set_xlabel("number of factors p"); a.set_ylabel("composite index I(p)")
a.set_title(f"(a) True p = 5 chosen in {int((sel.selected == 5).sum())}/{len(sel)} runs", loc="left")
a.legend(loc="lower center", ncol=2)

# b  EVLS coverage
ev = pd.read_csv(EVLS)
for k, (sg, lab, col) in enumerate((("DISP (dQ)", "SD from full DISP interval", S2),
                                    ("DISP (half)", "SD = half DISP interval (default)", S1))):
    e = ev[ev.sigma == sg]
    for lev, cn in ((0, "coverage_1sd"), (1, "coverage_2sd")):
        xx = lev + (k - 0.5) * 0.3
        b.scatter(xx + jitter(len(e), 0.06, lev + 3 * k), e[cn], s=5, color=col, alpha=0.4, lw=0,
                  label=lab if lev == 0 else None)
        b.hlines(e[cn].median(), xx - 0.12, xx + 0.12, color=INK, lw=1.4)
b.axhline(68.3, color=INK2, lw=0.8, ls=(0, (3, 2))); b.axhline(95.4, color=INK2, lw=0.8, ls=(0, (3, 2)))
b.set_xticks([0, 1]); b.set_xticklabels(["±1 SD (nominal 68%)", "±2 SD (nominal 95%)"]); b.set_ylim(0, 100)
b.set_ylabel("coverage of true daily\ncontributions (%)")
b.set_title("(b) EVLS intervals", loc="left")
b.legend(loc="lower right", markerscale=2.5)

st = pd.read_csv(STEPS)
x = np.arange(len(SHAPES)); w = 0.36

# c  false positives
s0 = st[st.step_true_pct == 0].set_index("shape").reindex([s for s, _ in SHAPES])
c.bar(x - w / 2, s0.rejected_model_pct, w, color=S2, label="model p-value")
c.bar(x + w / 2, s0.rejected_placebo_pct, w, color=S1, label="permutation p-value")
c.axhline(5, color=INK2, lw=0.8, ls=(0, (3, 2))); c.text(-0.5, 5.4, "5%", color=INK2, ha="left", fontsize=8)
c.set_xticks(x); c.set_xticklabels([l for _, l in SHAPES])
c.set_ylabel("series with p < 0.05 (%)"); c.set_ylim(0, 20)
c.set_title("(c) Step test, no true step", loc="left")
c.legend(loc="upper center")

# d  detection of true steps (permutation p-value) and median estimate
for k, (tru, col) in enumerate(((20, S3), (40, S4))):
    s = st[st.step_true_pct == tru].set_index("shape").reindex([sh for sh, _ in SHAPES])
    xx = x + (k - 0.5) * w
    d.bar(xx, s.rejected_placebo_pct, w, color=col, label=f"true step +{tru}%")
    for xi, r, est in zip(xx, s.rejected_placebo_pct, s.median_est_pct):
        d.text(xi, r + 1.2, f"{est:+.0f}", ha="center", fontsize=7.5, color=INK)
d.set_xticks(x); d.set_xticklabels([l for _, l in SHAPES])
d.set_ylabel("series with permutation p < 0.05 (%)"); d.set_ylim(0, 62)
d.set_title("(d) Step test, true steps", loc="left")
d.legend(loc="upper left")

for axx in (c, d):
    axx.grid(axis="x", visible=False)
fig.savefig(f"{OUT}/Figure2_validation.png", dpi=300, bbox_inches="tight")
fig.savefig(f"{OUT}/Figure2_validation.pdf", bbox_inches="tight")
print("ok")
