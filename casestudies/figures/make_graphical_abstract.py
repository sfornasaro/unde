"""Graphical abstract for Analytica Chimica Acta (13 x 5 cm), in the graphic style of Fig. 1 and of the unde logo.
Usage: python3 make_graphical_abstract.py PAPER_DATA OUTDIR LOGO_WHITE.png
(LOGO_WHITE: logo/unde-logo-white.svg rendered with rsvg-convert -w 1600)"""
import sys, os
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

D, OUT, LOGO = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(OUT, exist_ok=True)
PAL = ["#36a3a0", "#2b8a99", "#2a6aa0", "#24609a", "#1b4a78"]
NAVY, BLUE, TEAL, ORANGE, GREY, INK, LINE, PALE = "#1b4a78", "#2a6aa0", "#2b8a99", "#e4632d", "#6b6a66", "#2b2a27", "#c9c7c0", "#eef3f7"
plt.rcParams.update({"font.family": "DejaVu Sans"})
rng = np.random.default_rng(7)

# ---- Queens (NY): measured sulfate, sulfate factor of standard PMF and of unde with harmonized weights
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


meas = run(X.set_index("date")["Sulfate"])
std = run(cs[cs.factor == fs].set_index("date")["ugm3"])
fin = run(cf[cf.factor == ff].set_index("date")["ugm3"])
BRK = pd.Timestamp("2015-11-20")

W, H = 13 / 2.54, 5 / 2.54
fig = plt.figure(figsize=(W, H))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")

logo = mpimg.imread(LOGO)                       # white logo without subtitle, for the header of card 3

# ---- three cards
m, gx = 0.05, 0.17
cw = (W - 2 * m - 2 * gx) / 3
ch = H - 0.10
hh, ph, fh = 0.29, 1.20, 0.30
cards = [("Lab change", NAVY), ("Standard PMF", ORANGE), ("unde", BLUE)]
panels = []
for i, (name, hc) in enumerate(cards):
    x = m + i * (cw + gx); y = 0.05
    ax.add_patch(FancyBboxPatch((x, y), cw, ch, boxstyle="round,pad=0,rounding_size=0.05", fc="white", ec=LINE, lw=0.7))
    ax.add_patch(FancyBboxPatch((x, y + ch - hh), cw, hh, boxstyle="round,pad=0,rounding_size=0.05", fc=hc, ec=hc, lw=0))
    ax.add_patch(plt.Rectangle((x, y + ch - hh), cw, 0.08, fc=hc, ec=hc, lw=0))
    ax.add_patch(plt.Circle((x + 0.13, y + ch - hh / 2), 0.08, fc="white", ec="none"))
    ax.text(x + 0.13, y + ch - hh / 2 - 0.004, str(i + 1), ha="center", va="center", fontsize=6.5, weight="bold", color=hc)
    if name == "unde":
        lh = 0.215; lw = lh * logo.shape[1] / logo.shape[0]
        la = fig.add_axes([(x + 0.27) / W, (y + ch - hh / 2 - lh / 2) / H, lw / W, lh / H]); la.imshow(logo); la.axis("off")
    else:
        ax.text(x + 0.26, y + ch - hh / 2 - 0.004, name, ha="left", va="center", fontsize=7.5, weight="bold", color="white")
    py = y + ch - hh - 0.05 - ph
    ax.add_patch(FancyBboxPatch((x + 0.05, py), cw - 0.10, ph, boxstyle="round,pad=0,rounding_size=0.04", fc=PALE, ec="none"))
    panels.append((x, py))
    if i < 2:
        ax.add_patch(FancyArrowPatch((x + cw + 0.02, y + ch / 2), (x + cw + gx - 0.02, y + ch / 2),
                                     arrowstyle="-|>", mutation_scale=8, color=TEAL, lw=1.3))


def footer(i, big, col, small):
    x = m + i * (cw + gx); yf = 0.05 + 0.15
    t1 = ax.text(x + 0.10, yf, big, fontsize=11, weight="bold", color=col, va="center", ha="left")
    fig.canvas.draw(); bb = t1.get_window_extent().transformed(ax.transData.inverted())
    ax.text(bb.x1 + 0.06, yf, small, fontsize=5.8, color=GREY, va="center", ha="left", linespacing=1.1)


# 1: data matrix with the date of the change, MDL by period (grey) and harmonized MDL (blue), as panel 1 of Fig. 1
x, py = panels[0]
a = fig.add_axes([(x + 0.10) / W, (py + 0.05) / H, (cw - 0.20) / W, (ph - 0.10) / H])
ym = 100 * (ph - 0.10) / (cw - 0.20); a.set_xlim(0, 100); a.set_ylim(0, ym); a.axis("off")
nr, nc, cwc, chc, g = 6, 7, 6.2, ym / 8.2, 1.2
y0 = (ym - nr * (chc + g)) / 2
for r in range(nr):
    for c in range(nc):
        a.add_patch(FancyBboxPatch((2 + c * (cwc + g), y0 + r * (chc + g)), cwc, chc, boxstyle="round,pad=0,rounding_size=1.0",
                                   fc=PAL[r % 5], ec="none", alpha=0.25 + 0.6 * rng.uniform(0.25, 1)))
xd = 2 + 4 * (cwc + g) - g / 2
a.plot([xd, xd], [y0 - 3, y0 + nr * (chc + g) + 1], color=INK, lw=0.8, ls=(0, (2, 1.5)))
gx0, gx1, gb = 60, 98, y0 + 2
a.plot([gx0, gx0], [gb, ym - 4], color=LINE, lw=0.7); a.plot([gx0, gx1], [gb, gb], color=LINE, lw=0.7)
xm = gx0 + 0.55 * (gx1 - gx0)
a.plot([gx0, xm, xm, gx1], [gb + 0.15 * ym, gb + 0.15 * ym, gb + 0.55 * ym, gb + 0.55 * ym], color=GREY, lw=1.4)
a.plot([xm, xm], [gb - 2, ym - 4], color=INK, lw=0.7, ls=(0, (2, 1.5)))
a.text(gx0 + 2, ym - 3, "MDL", fontsize=5.6, color=GREY, va="top")
footer(0, "×2–12", GREY, "MDL\nat the change")


def curves(i, fac, col, tr_f):
    x, py = panels[i]
    a = fig.add_axes([(x + 0.10) / W, (py + 0.06) / H, (cw - 0.20) / W, (ph - 0.12) / H])
    a.plot(meas.index, meas.values, color=TEAL, lw=1.5, solid_capstyle="round")
    a.plot(fac.index, fac.values, color=col, lw=1.8, solid_capstyle="round")
    a.plot([BRK, BRK], [0.035, 2.0], color=INK, lw=0.7, ls=(0, (2, 1.5)))
    a.set_yscale("log"); a.set_ylim(0.035, 6); a.set_xlim(pd.Timestamp("2010-01-01"), pd.Timestamp("2020-01-01"))
    a.axis("off")
    a.text(pd.Timestamp("2019-12-15"), 4.6, "measured  −11 %/yr", color=TEAL, fontsize=5.8, weight="bold", ha="right", va="center")
    a.text(pd.Timestamp("2019-12-15"), 2.75, "factor  " + tr_f, color=col, fontsize=5.8, weight="bold", ha="right", va="center")
    a.text(pd.Timestamp("2010-02-01"), 0.04, "Queens, sulfate", color=GREY, fontsize=5.4, va="bottom")


curves(1, std, ORANGE, "−21 %/yr")
footer(1, "6.0", ORANGE, "%/yr trend gap\nsix sites")
curves(2, fin, BLUE, "−13 %/yr")
footer(2, "0.8", BLUE, "%/yr trend gap\nsix sites")
fig.savefig(f"{OUT}/graphical_abstract.png", dpi=600); fig.savefig(f"{OUT}/graphical_abstract.pdf")
print(ff, fs)
