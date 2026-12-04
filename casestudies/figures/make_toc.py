"""TOC graphic (3.25 x 1.75 in): Queens sulfate, measured vs standard and corrected PMF factor."""
import sys, os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates

D = sys.argv[1] if len(sys.argv) > 1 else "paper_data"
OUT = sys.argv[2] if len(sys.argv) > 2 else "out"
os.makedirs(OUT, exist_ok=True)
C_STD, C_COR, C_MEAS, INK2 = "#eb6834", "#2a78d6", "#52514e", "#52514e"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2})
s = "360810124"
X = pd.read_csv(f"{D}/species_{s}.csv", parse_dates=["date"])
cs = pd.read_csv(f"{D}/contrib_standard_{s}.csv", parse_dates=["date"])
cf = pd.read_csv(f"{D}/contrib_final_{s}.csv", parse_dates=["date"])
sh = pd.read_csv(f"{D}/results__shares.csv")
sh = sh[(sh.site == "Queens") & (sh.species == "Sulfate")]
fs = sh.loc[sh.share_before.idxmax(), "factor"]
P = pd.read_csv(f"{D}/profiles_final_{s}.csv").set_index("species")
t = pd.read_csv(f"{D}/trends_final_{s}.csv"); t = t.loc[:, ~t.columns.duplicated()].set_index("factor")
mass = P.div(P.sum(axis=0), axis=1).loc["Sulfate"] * t["mean_ugm3"].reindex(P.columns).values
ff = t.loc[mass.idxmax(), "label"]


def run(v):
    lx = np.log(v.clip(lower=1e-3)).resample("MS").mean()
    return np.exp(lx.rolling(12, center=True, min_periods=6).mean())


series = [(X.set_index("date")["Sulfate"], C_MEAS, "measured  −11 %/yr"),
          (cs[cs.factor == fs].set_index("date")["ugm3"], C_STD, "standard PMF  −21 %/yr"),
          (cf[cf.factor == ff].set_index("date")["ugm3"], C_COR, "corrected (unde)  −13 %/yr")]
fig, ax = plt.subplots(figsize=(3.25, 1.75))
ylab = [0.36, 0.24, 0.16]
for v, c, lab in series:
    r = run(v)
    ax.plot(r.index, r.values, color=c, lw=1.8)
    ax.text(pd.Timestamp("2010-03-01"), ylab.pop(0), lab, color=c, fontsize=7, va="center", weight="bold")
ax.axvline(pd.Timestamp("2015-11-20"), color=INK2, lw=0.8, ls=(0, (3, 2)))
ax.text(pd.Timestamp("2015-12-20"), 0.98, "lab change", transform=ax.get_xaxis_transform(), va="top", fontsize=7, color=INK2)
ax.set_yscale("log")
ax.set_ylabel("sulfate, µg/m³", fontsize=7)
ax.set_title("Queens, NY: sulfate source trend", loc="left", fontsize=8)
ax.xaxis.set_major_locator(mdates.YearLocator(3)); ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
ax.tick_params(labelsize=7)
ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
ax.set_xlim(pd.Timestamp("2010-01-01"), pd.Timestamp("2020-01-01"))
ax.set_ylim(0.08, 3)
ax.set_yticks([0.1, 0.3, 1, 3]); ax.set_yticklabels(["0.1", "0.3", "1", "3"])
fig.subplots_adjust(left=0.15, right=0.99, top=0.88, bottom=0.14)
fig.savefig(f"{OUT}/toc.png", dpi=600); fig.savefig(f"{OUT}/toc.pdf")
print("ok", fs, ff)
