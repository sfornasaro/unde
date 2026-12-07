"""SI figures that can be closed with the data at hand.
Usage: python3 make_figs_si.py PAPER_DATA OUT TRENDTESTS_CSV STEPS_STD_CSV STEPS_FINAL_CSV
"""
import sys, os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.colors import TwoSlopeNorm, LinearSegmentedColormap

D, OUT, TT, SSTD, SFIN = sys.argv[1:6]
os.makedirs(OUT, exist_ok=True)
C_STD, C_COR, INK, INK2, GRID = "#eb6834", "#2a78d6", "#2b2a27", "#52514e", "#d9d7d0"
CAT = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#8a5cd1", "#52514e", "#d14d8b", "#3fb8c9"]
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 8.5, "axes.labelsize": 8,
                     "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.labelcolor": INK, "axes.titleweight": "bold",
                     "axes.titlelocation": "left"})
SITES = {"360810124": "Queens", "010730023": "Birmingham", "060658001": "Rubidoux",
         "482011039": "Houston", "490353006": "Salt Lake City", "550270001": "Horicon"}
BRK = [pd.Timestamp("2015-11-20"), pd.Timestamp("2018-10-01")]


def save(fig, name):
    fig.savefig(f"{OUT}/{name}.pdf"); fig.savefig(f"{OUT}/{name}.png", dpi=300); plt.close(fig)
    print("written", name)


def breaks(ax):
    for b in BRK:
        ax.axvline(b, color=INK2, lw=0.7, ls=(0, (3, 2)), zorder=0)


# ---------------- Figure S3: trend tests -----------------------------------------------------
t = pd.read_csv(TT)
fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.8), gridspec_kw=dict(wspace=0.35))
for ax, tr, ttl, ylab in [(axs[0], 0, "(a) No true trend: false positives", "Series with p < 0.05 (%)"),
                          (axs[1], -3, "(b) True trend −3 %/yr: power", "Series with p < 0.05 (%)")]:
    s = t[t.trend_true_pct == tr].sort_values("ar")
    ax.plot(s.ar, s.significant_classic_pct, "-o", color=C_STD, ms=5, lw=1.6, label="classic MK, individual samples")
    ax.plot(s.ar, s.significant_corrected_pct, "-o", color=C_COR, ms=5, lw=1.6, label="corrected MK, monthly means")
    if tr == 0:
        ax.axhline(5, color=INK2, lw=0.8, ls=(0, (3, 2)))
        ax.text(0.81, 6.5, "nominal 5%", color=INK2, ha="right")
        ax.set_ylim(0, 55)
    else:
        ax.set_ylim(75, 101)
    ax.set_xlabel("AR(1) coefficient of the noise"); ax.set_ylabel(ylab); ax.set_title(ttl)
    ax.set_xticks([0, 0.3, 0.6, 0.8]); ax.grid(axis="y", color=GRID, lw=0.5)
axs[0].legend(frameon=False, loc="upper left")
fig.subplots_adjust(bottom=0.17, top=0.9)
save(fig, "figS3_trendtests")

# ---------------- Figure S5: MDL by year --------------------------------------------------------
m = pd.read_csv(f"{D}/results__mdl_check.csv")
els = ["Iron", "Barium", "Lead", "Calcium", "Copper", "Bromine", "Manganese", "Chlorine", "Sulfur"]
fig, axs = plt.subplots(3, 3, figsize=(7.0, 6.0), sharex=True, gridspec_kw=dict(hspace=0.45, wspace=0.35))
for ax, el in zip(axs.ravel(), els):
    for i, (s, nm) in enumerate(SITES.items()):
        d = m[(m.site_name == nm) & (m.element == el)].sort_values("year")
        ax.plot(d.year, d.mdl_median * 1000, "-o", ms=2.5, lw=1.0, color=CAT[i], label=nm)
    ax.set_yscale("log"); ax.set_title(el)
    ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    for b in (2015 + 324 / 365, 2018 + 273 / 365):
        ax.axvline(b, color=INK2, lw=0.7, ls=(0, (3, 2)), zorder=0)
    ax.set_xticks([2010, 2013, 2016, 2019])
for ax in axs[:, 0]:
    ax.set_ylabel("median MDL (ng/m³)")
h, l = axs[0, 0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=6, frameon=False, bbox_to_anchor=(0.5, -0.01))
fig.subplots_adjust(bottom=0.1, top=0.95)
save(fig, "figS5_mdl")

# ---------------- Figure S6: species steps at both dates ------------------------------------------
cmap = LinearSegmentedColormap.from_list("div", ["#2a78d6", "#f7f6f2", "#eb6834"])
std, fin = pd.read_csv(SSTD), pd.read_csv(SFIN)
order_sites = list(SITES.values())
sp = (std.groupby("species").step_pct.median().abs().sort_values(ascending=False).index.tolist())
fig, axs = plt.subplots(1, 4, figsize=(7.0, 8.6), sharey=True, gridspec_kw=dict(wspace=0.08))
fig.subplots_adjust(left=0.17, right=0.98, top=0.97, bottom=0.07)
panels = [(std, "step_pct", "step_p", "(a) Standard, 2015"), (std, "step2_pct", "step2_p", "(b) Standard, 2018"),
          (fin, "step_pct", "step_p", "(c) Harmon., 2015"), (fin, "step2_pct", "step2_p", "(d) Harmon., 2018")]
for ax, (d, c, p, ttl) in zip(axs, panels):
    M = d.pivot_table(index="species", columns="site_name", values=c).reindex(index=sp, columns=order_sites)
    P = d.pivot_table(index="species", columns="site_name", values=p).reindex(index=sp, columns=order_sites)
    im = ax.imshow(np.clip(M.values, -100, 100), aspect="auto", cmap=cmap, norm=TwoSlopeNorm(0, -100, 100))
    yy, xx = np.where(P.values < 0.05)
    ax.scatter(xx, yy, s=6, color=INK, marker="o", lw=0)
    ax.set_xticks(range(len(order_sites))); ax.set_xticklabels(["Q", "B", "R", "Ho", "SLC", "Hor"])
    ax.set_title(ttl, fontsize=8)
    for spn in ax.spines.values():
        spn.set_visible(False)
axs[0].set_yticks(range(len(sp))); axs[0].set_yticklabels(sp)
cb = fig.colorbar(im, ax=axs, orientation="horizontal", fraction=0.025, pad=0.05, aspect=50)
cb.set_label("Step (%), clipped at ±100; dot: permutation p < 0.05")
save(fig, "figS6_species_steps")

# ---------------- Figures S7-S12: profiles and contributions --------------------------------------
for k, (s, nm) in enumerate(SITES.items(), start=7):
    P = pd.read_csv(f"{D}/profiles_final_{s}.csv").set_index("species")
    C = pd.read_csv(f"{D}/contrib_final_{s}.csv", parse_dates=["date"])
    T = pd.read_csv(f"{D}/trends_final_{s}.csv"); T = T.loc[:, ~T.columns.duplicated()]
    labs = dict(zip(T.factor, T.label))
    mean = T.set_index("factor")["mean_ugm3"].reindex(P.columns).values
    mass = P.div(P.sum(axis=0), axis=1) * mean          # species mass apportioned to each factor
    share = mass.div(mass.sum(axis=1).replace(0, np.nan), axis=0)  # share of each species in each factor
    nf = P.shape[1]
    fig, axs = plt.subplots(nf, 2, figsize=(7.0, 1.15 * nf + 0.6), gridspec_kw=dict(width_ratios=[1.35, 1], hspace=0.55, wspace=0.18))
    x = np.arange(len(P.index))
    for i, f in enumerate(P.columns):
        lab = labs.get(f, f)
        a, b = axs[i, 0], axs[i, 1]
        a.bar(x, share[f].values * 100, color=CAT[i % len(CAT)], width=0.75)
        a.set_ylim(0, 100); a.set_yticks([0, 50, 100]); a.set_xlim(-0.6, len(x) - 0.4)
        a.set_title(lab.replace("Total Nitrate", "Nitrate"), fontsize=8)
        a.set_xticks(x); a.set_xticklabels(P.index if i == nf - 1 else [], rotation=90, fontsize=6.5 if len(x) > 30 else 8)
        a.grid(axis="y", color=GRID, lw=0.4)
        c = C[C.factor == lab].set_index("date").ugm3.resample("MS").mean()
        b.plot(c.index, c.values, color=CAT[i % len(CAT)], lw=1.0)
        breaks(b); b.set_ylim(bottom=0)
        b.xaxis.set_major_locator(mdates.YearLocator(2)); b.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
        if i < nf - 1:
            b.set_xticklabels([])
    axs[nf // 2, 0].set_ylabel("share of species in factor (%)")
    axs[nf // 2, 1].set_ylabel("µg/m³ (monthly mean)")
    fig.suptitle(f"{nm}: final solution, {nf} factors", x=0.01, ha="left", fontsize=9, weight="bold")
    fig.subplots_adjust(top=1 - 0.6 / (1.15 * nf + 0.6), bottom=0.9 / (1.15 * nf + 0.6) + 0.02, left=0.08, right=0.98)
    save(fig, f"figS{k}_{nm.replace(' ', '')}")

# ---------------- Figure S13: ventilation coefficient ---------------------------------------------
fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.9), gridspec_kw=dict(wspace=0.3, width_ratios=[1, 1.6]))
for i, (s, nm) in enumerate(SITES.items()):
    v = pd.read_csv(f"{D}/meteo_{s}.csv", parse_dates=["time"]).set_index("time").vc
    mon = v.resample("MS").mean()
    clim = mon.groupby(mon.index.month).mean()
    axs[0].plot(clim.index, clim.values, "-o", ms=2.5, lw=1.2, color=CAT[i], label=nm)
    lm = np.log(mon)
    des = lm - lm.groupby(lm.index.month).transform("mean")
    axs[1].plot(des.index, np.exp(des.rolling(12, center=True, min_periods=6).mean()), lw=1.2, color=CAT[i])
axs[0].set_yscale("log"); axs[0].set_xticks(range(1, 13))
axs[0].yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
axs[0].yaxis.set_minor_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}" if str(int(v))[0] in "25" else "")); axs[0].set_xticklabels("JFMAMJJASOND")
axs[0].set_ylabel("VC (m²/s), monthly mean"); axs[0].set_title("(a) Annual cycle")
axs[1].set_ylabel("VC ratio to site mean\n(deseasonalized, 12-month)"); axs[1].set_title("(b) Trend")
axs[1].axhline(1, color=INK2, lw=0.6); breaks(axs[1])
axs[1].xaxis.set_major_locator(mdates.YearLocator(2)); axs[1].xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, frameon=False, loc="lower center", ncol=6, bbox_to_anchor=(0.5, 0.0))
fig.subplots_adjust(bottom=0.25, top=0.9, left=0.09, right=0.98)
save(fig, "figS13_vc")
