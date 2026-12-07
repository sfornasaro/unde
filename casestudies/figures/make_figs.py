"""Figures 2-5 and Table 1 of the unde article (draft), from paper_data/ exported by export_paper.R."""
import sys, os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates

D = sys.argv[1] if len(sys.argv) > 1 else "paper_data"
OUT = sys.argv[2] if len(sys.argv) > 2 else "figs"
os.makedirs(OUT, exist_ok=True)

# reference palette (light): standard = orange, corrected = blue, measured = ink grey
C_STD, C_COR, C_MEAS = "#eb6834", "#2a78d6", "#52514e"
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 8.5, "axes.labelsize": 8,
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.6, "legend.frameon": False, "legend.fontsize": 8, "savefig.dpi": 300,
})
BRK = pd.Timestamp("2015-11-20")
SITES = {"360810124": "Queens", "010730023": "Birmingham", "060658001": "Rubidoux",
         "482011039": "Houston", "490353006": "Salt Lake City", "550270001": "Horicon"}
ORDER = list(SITES.values())


def save(fig, name):
    fig.savefig(f"{OUT}/{name}.png", bbox_inches="tight")
    fig.savefig(f"{OUT}/{name}.pdf", bbox_inches="tight")
    plt.close(fig)


def trends(kind, s):
    t = pd.read_csv(f"{D}/trends_{kind}_{s}.csv")
    return t.loc[:, ~t.columns.duplicated()]


def main_factor_final(s, species):
    """Factor of the chosen final solution holding most of a species (from profiles x mean contributions)."""
    P = pd.read_csv(f"{D}/profiles_final_{s}.csv").set_index("species")
    t = trends("final", s).set_index("factor")
    frac = P.div(P.sum(axis=0), axis=1)                      # mass fraction of the species in each factor
    mass = frac.loc[species] * t["mean_ugm3"].reindex(P.columns).values
    k = mass.idxmax()
    return t.loc[k, "label"]


def main_factor_standard(s, species):
    sh = pd.read_csv(f"{D}/results__shares.csv")
    sh = sh[(sh.site == SITES[s]) & (sh.species == species)]
    return sh.loc[sh.share_before.idxmax(), "factor"]


meas = pd.read_csv(f"{D}/results_harmonized__steps_species.csv")
meas_tr = {(r.site_name, r.species): r.trend for r in meas.itertuples()}

# ---------------------------------------------------------------- table of trends (used by figs 4)
rows = []
for s, n in SITES.items():
    for sp, short in (("Sulfate", "SO4"), ("Total Nitrate", "NO3")):
        fs, ff = main_factor_standard(s, sp), main_factor_final(s, sp)
        ts = trends("standard", s).set_index("label").loc[fs]
        tf = trends("final", s).set_index("label").loc[ff]
        rows.append(dict(site=n, species=short, measured=meas_tr[(n, sp)],
                         factor_standard=fs, trend_standard=ts.trend, step_standard=ts.step_pct, step_p_standard=ts.step_p,
                         factor_final=ff, trend_final=tf.trend, step_final=tf.step_pct, step_p_final=tf.step_p))
TR = pd.DataFrame(rows)
TR.to_csv(f"{OUT}/trend_comparison.csv", index=False)

# ---------------------------------------------------------------- Fig. 2: the symptom
def monthly(df, col):
    v = df.set_index("date")[col]
    lx = np.log(v.clip(lower=1e-3)).resample("MS").mean()
    return np.exp(lx), np.exp(lx.rolling(12, center=True, min_periods=6).mean())

fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.7), sharey=False)
for ax, (s, sp, short) in zip(axes, (("360810124", "Sulfate", "sulfate"), ("060658001", "Total Nitrate", "nitrate"))):
    X = pd.read_csv(f"{D}/species_{s}.csv", parse_dates=["date"])
    cs = pd.read_csv(f"{D}/contrib_standard_{s}.csv", parse_dates=["date"])
    cf = pd.read_csv(f"{D}/contrib_final_{s}.csv", parse_dates=["date"])
    fs, ff = main_factor_standard(s, sp), main_factor_final(s, sp)
    series = [(X.rename(columns={sp: "v"}), "v", C_MEAS, f"measured {short}"),
              (cs[cs.factor == fs].rename(columns={"ugm3": "v"}), "v", C_STD, "factor, standard PMF"),
              (cf[cf.factor == ff].rename(columns={"ugm3": "v"}), "v", C_COR, "factor, corrected PMF")]
    for df, col, c, lab in series:
        m, r = monthly(df, col)
        ax.plot(m.index, m.values, color=c, lw=0.6, alpha=0.35)
        ax.plot(r.index, r.values, color=c, lw=2, label=lab)
    ax.axvline(BRK, color=INK2, lw=0.8, ls=(0, (3, 2)))
    ax.text(BRK, 1.0, " laboratory change\n 20 Nov 2015", transform=ax.get_xaxis_transform(), va="top", fontsize=8, color=INK2)
    ax.set_yscale("log")
    ax.set_title(f"{SITES[s]}: {short}", loc="left", color=INK)
    ax.set_ylabel("µg/m³ (monthly geometric mean;\nline: 12-month running mean)")
    ax.xaxis.set_major_locator(mdates.YearLocator(2)); ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
axes[0].legend(loc="lower left")
fig.tight_layout()
save(fig, "fig2_symptom")

# ---------------------------------------------------------------- Fig. 3: the causes
fig = plt.figure(figsize=(7.2, 6.8))
gs = fig.add_gridspec(2, 2, height_ratios=[1.3, 1], hspace=0.42, wspace=0.38)
# (a) steps in measured species, standard vs harmonized: median over sites and number of significant sites
a = fig.add_subplot(gs[0, :])
st = pd.read_csv(f"{D}/results__steps_species.csv"); sh = pd.read_csv(f"{D}/results_harmonized__steps_species.csv")
def summ(d):
    d = d.copy(); d["sig"] = d.step_p < 0.05
    return d.groupby("species").agg(med=("step_pct", "median"), nsig=("sig", "sum"))
A, B = summ(st), summ(sh)
keep = ["Cerium", "Barium", "Lead", "Selenium", "Manganese", "Copper", "Arsenic", "Titanium", "EC", "OC",
        "Total Nitrate", "Sulfate", "Vanadium", "Potassium Ion", "Ammonium Ion", "Chlorine", "Phosphorus"]
keep = [k for k in keep if k in A.index]
A, B = A.loc[keep], B.reindex(keep)
order = (A.med).sort_values().index
y = np.arange(len(order))
clip = lambda v: np.clip(v, -100, 600)
a.hlines(y, clip(A.loc[order].med), clip(B.loc[order].med), color=GRID, lw=2)
a.scatter(clip(A.loc[order].med), y, s=18 + 6 * A.loc[order].nsig, color=C_STD, label="standard data treatment", zorder=3)
a.scatter(clip(B.loc[order].med), y, s=18 + 6 * B.loc[order].nsig, color=C_COR, label="harmonized MDL and uncertainty", zorder=3)
for yy, sp in zip(y, order):
    if A.loc[sp].med > 600:
        a.text(600, yy, f" {A.loc[sp].med:+.0f}%", va="center", fontsize=8, color=C_STD)
a.set_yticks(y); a.set_yticklabels(order, fontsize=8)
a.axvline(0, color=INK2, lw=0.8)
a.set_xlabel("step at 20 Nov 2015 in the measured species (median of 6 sites, %)\nmarker size: number of sites with permutation p < 0.05")
a.set_title("a  Steps in the measured species", loc="left")
a.legend(loc="lower right")
# (b) relative uncertainty after / before
b = fig.add_subplot(gs[1, 0])
u0 = pd.read_csv(f"{D}/results__uncertainty_step.csv"); u1 = pd.read_csv(f"{D}/results_final__uncertainty_step.csv")
sp_b = ["Iron", "Copper", "Bromine", "Calcium", "Aluminum", "Silicon", "OC", "EC", "Total Nitrate", "Sulfate"]
m0 = u0.groupby("species").ratio.median().reindex(sp_b); m1 = u1.groupby("species").ratio.median().reindex(sp_b)
yb = np.arange(len(sp_b))
b.hlines(yb, m1, m0, color=GRID, lw=2)
b.scatter(m0, yb, color=C_STD, s=20, zorder=3); b.scatter(m1, yb, color=C_COR, s=20, zorder=3)
b.axvline(1, color=INK2, lw=0.8)
b.set_yticks(yb); b.set_yticklabels(sp_b, fontsize=8); b.set_xscale("log")
b.set_xticks([1, 2, 4]); b.set_xticklabels(["×1", "×2", "×4"]); b.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
b.set_xlabel("relative uncertainty in the fit, after / before\n(median of sites)")
b.set_title("b  Weights change at the break", loc="left")
# (c) share of sulfate in the sulfate factor before and after
c = fig.add_subplot(gs[1, 1])
s0 = pd.read_csv(f"{D}/results__shares.csv"); s1 = pd.read_csv(f"{D}/results_final__shares.csv")
def top(d):
    d = d[d.species == "Sulfate"]
    return d.loc[d.groupby("site").share_before.idxmax()].set_index("site")
t0, t1 = top(s0).reindex(ORDER), top(s1).reindex(ORDER)
yc = np.arange(len(ORDER))
for yy, (bf, af) in enumerate(zip(t0.share_before, t0.share_after)):
    c.annotate("", xy=(100 * af, yy + 0.15), xytext=(100 * bf, yy + 0.15),
               arrowprops=dict(arrowstyle="-|>", color=C_STD, lw=1.4, mutation_scale=8))
for yy, (bf, af) in enumerate(zip(t1.share_before, t1.share_after)):
    c.annotate("", xy=(100 * af, yy - 0.15), xytext=(100 * bf, yy - 0.15),
               arrowprops=dict(arrowstyle="-|>", color=C_COR, lw=1.4, mutation_scale=8))
c.set_yticks(yc); c.set_yticklabels(ORDER, fontsize=8); c.set_xlim(45, 102); c.set_ylim(-0.6, len(ORDER) + 0.6)
c.set_xlabel("sulfate in its factor (%), before → after the break")
c.set_title("c  PMF moves sulfate between factors", loc="left")
c.plot([], [], color=C_STD, label="standard"); c.plot([], [], color=C_COR, label="corrected")
c.legend(loc="upper left", ncol=2)
save(fig, "fig3_causes")

# ---------------------------------------------------------------- Fig. 4: the check
fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.4))
for ax, sp, title in zip(axes, ("SO4", "NO3"), ("a  Sulfate", "b  Nitrate")):
    d = TR[TR.species == sp]
    lo = min(d[["measured", "trend_standard", "trend_final"]].min()) - 1.5
    hi = max(1.5, d.trend_standard.max() + 1)
    ax.plot([lo, hi], [lo, hi], color=INK2, lw=0.8, ls=(0, (3, 2)))
    ax.text(lo + 1, lo + 0.4, "1:1", color=INK2, fontsize=8)
    for r in d.itertuples():
        ax.plot([r.measured, r.measured], [r.trend_standard, r.trend_final], color=GRID, lw=1.5, zorder=1)
    ax.scatter(d.measured, d.trend_standard, color=C_STD, s=26, zorder=3, label="standard PMF")
    ax.scatter(d.measured, d.trend_final, color=C_COR, s=26, zorder=3, label="corrected PMF")
    off = {("NO3", "Houston"): 0.25, ("NO3", "Horicon"): -0.25}
    for r in d.itertuples():
        ax.text(r.measured + 0.15, r.trend_standard + off.get((sp, r.site), 0), r.site, fontsize=8, color=INK2, va="center")
    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi); ax.set_aspect("equal")
    ax.set_xlabel("trend of the measured species (%/yr)"); ax.set_ylabel("trend of the PMF factor (%/yr)")
    mae0 = (d.trend_standard - d.measured).abs().mean(); mae1 = (d.trend_final - d.measured).abs().mean()
    ax.set_title(f"{title}: mean |difference| {mae0:.1f} → {mae1:.1f} %/yr", loc="left")
axes[0].legend(loc="upper left")
fig.tight_layout()
save(fig, "fig4_check")

# ---------------------------------------------------------------- Fig. 5: the other steps
fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.1))
F = pd.concat([trends("final", s).assign(site_name=n) for s, n in SITES.items()])
a = axes[0]
pc, pm = F.classic_mk_p.clip(1e-12), F.mk_p.clip(1e-12)
disc = (pc < 0.05) & (pm >= 0.05)
a.scatter(pc[~disc], pm[~disc], s=16, color=C_MEAS, alpha=0.7, label="agree")
a.scatter(pc[disc], pm[disc], s=22, color=C_STD, label=f"significant only with the classic test ({disc.sum()} of {len(F)})")
a.set_xscale("log"); a.set_yscale("log")
a.axvline(0.05, color=INK2, lw=0.8, ls=(0, (3, 2))); a.axhline(0.05, color=INK2, lw=0.8, ls=(0, (3, 2)))
a.set_xlabel("p, Mann-Kendall on daily values"); a.set_ylabel("p, corrected for autocorrelation")
a.set_title("a  Trend tests", loc="left"); a.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), fontsize=8, ncol=1)
b = axes[1]
g = F.assign(shift=F.dn_trend - F.trend).groupby("site_name").agg(vc=("vc_trend", "first"), shift=("shift", "median"),
                                                                     lo=("shift", "min"), hi=("shift", "max"))
b.plot([-4, 3], [-4, 3], color=INK2, lw=0.8, ls=(0, (3, 2)))
b.errorbar(g.vc, g["shift"], yerr=[g["shift"] - g.lo, g.hi - g["shift"]], fmt="o", color=C_COR, ms=4, lw=1, capsize=0)
for n, r in g.iterrows():
    b.text(r.vc + 0.12, r["shift"] - 0.25, n, fontsize=8, color=INK2, va="top")
b.set_xlabel("trend of the ventilation coefficient (%/yr)"); b.set_ylabel("DN-PMF trend − PMF trend (%/yr)\n(median and range of factors)")
b.set_title("b  Dilution normalization adds the VC trend", loc="left")
fig.tight_layout()
save(fig, "fig5_other")

# ---------------------------------------------------------------- Table 1
CITY = {"Queens": "New York, NY", "Birmingham": "Birmingham, AL", "Rubidoux": "Riverside, CA",
        "Houston": "Houston, TX", "Salt Lake City": "Salt Lake City, UT", "Horicon": "Horicon, WI"}
rows = []
for s, n in SITES.items():
    X = pd.read_csv(f"{D}/species_{s}.csv"); t = trends("final", s)
    rows.append({"Site": n, "AQS ID": s, "Location": CITY[n], "Sample days": len(X),
                 "Sulfate (µg/m³)": round(X["Sulfate"].mean(), 2), "Nitrate (µg/m³)": round(X["Total Nitrate"].mean(), 2),
                 "OC (µg/m³)": round(X["OC"].mean(), 2), "Factors": len(t),
                 "VC max/min": round(t.vc_amplitude.iloc[0], 1), "VC trend (%/yr)": round(t.vc_trend.iloc[0], 1)})
pd.DataFrame(rows).to_csv(f"{OUT}/table1_sites.csv", index=False)
print(TR.round(2).to_string(index=False))
print(pd.DataFrame(rows).to_string(index=False))
