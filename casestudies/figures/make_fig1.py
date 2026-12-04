"""Figure 1: the workflow of the unde application, one card per tab, each with a symbol
drawn in the style of the unde logo (tapered strands, teal-to-navy palette).
Usage: python3 make_fig1.py OUTDIR"""
import sys, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Polygon, Circle
from matplotlib.colors import to_rgb

OUT = sys.argv[1]
PAL = ["#36a3a0", "#2b8a99", "#2a6aa0", "#24609a", "#1b4a78"]   # logo strands, top to bottom
NAVY, BLUE, TEAL, GREY, INK, LINE, PALE = "#1b4a78", "#2a6aa0", "#2b8a99", "#6b6a66", "#2b2a27", "#c9c7c0", "#eef3f7"
plt.rcParams.update({"font.family": "DejaVu Sans"})
rng = np.random.default_rng(7)


# ---- logo-style strand: cubic Bezier centre line, width tapering to a point, round tail, gradient
def bez(p0, p1, p2, p3, n=120):
    t = np.linspace(0, 1, n)[:, None]
    return (1 - t) ** 3 * p0 + 3 * (1 - t) ** 2 * t * p1 + 3 * (1 - t) * t ** 2 * p2 + t ** 3 * p3


def strand(ax, p0, p3, w, color, bend=0.45, c1dy=0.0, c2dy=0.0, alpha=(0.7, 1.0), z=3):
    p0, p3 = np.array(p0, float), np.array(p3, float)
    dx = p3[0] - p0[0]
    p1 = np.array([p0[0] + bend * dx, p0[1] + c1dy]); p2 = np.array([p0[0] + bend * dx, p3[1] + c2dy])
    c = bez(p0, p1, p2, p3)
    d = np.gradient(c, axis=0); d /= np.linalg.norm(d, axis=1)[:, None]
    nrm = np.c_[-d[:, 1], d[:, 0]]
    hw = (w / 2) * (1 - np.linspace(0, 1, len(c)) ** 1.15)
    left, right = c + nrm * hw[:, None], c - nrm * hw[:, None]
    s = np.linspace(0, np.pi, 30)[:, None]                  # round tail, from the right edge round to the left edge
    tail = p0 + (w / 2) * (-np.cos(s) * nrm[0] - np.sin(s) * d[0])
    poly = np.vstack([left, right[::-1], tail])
    patch = Polygon(poly, closed=True, fc="none", ec="none", zorder=z)
    ax.add_patch(patch)
    x0, x1 = poly[:, 0].min(), poly[:, 0].max(); y0, y1 = poly[:, 1].min(), poly[:, 1].max()
    g = np.zeros((2, 200, 4)); g[..., :3] = to_rgb(color)
    a = np.clip(np.linspace(0, 1, 200) / 0.45, 0, 1); g[..., 3] = alpha[0] + (alpha[1] - alpha[0]) * a
    if dx < 0: g = g[:, ::-1]
    im = ax.imshow(g, extent=(x0, x1, y0, y1), origin="lower", aspect="auto", zorder=z, interpolation="bilinear")
    im.set_clip_path(patch)
    return c


def icon_axes(fig, x, y, w, h, W, H):
    a = fig.add_axes([x / W, y / H, w / W, h / H])
    a.set_xlim(0, 100); a.set_ylim(0, 100 * h / w); a.axis("off")
    return a


# ---- the six symbols (coordinates: x 0-100, y 0-100*h/w)
def ic_data(a, ym):
    nr, nc, cw_, chh, g = 6, 10, 5.0, 6.2, 1.0
    x0, y0 = 4, (ym - nr * (chh + g)) / 2
    br = 6
    for r in range(nr):
        for c in range(nc):
            v = rng.uniform(0.25, 1.0)
            col = PAL[r % 5]
            a.add_patch(FancyBboxPatch((x0 + c * (cw_ + g), y0 + r * (chh + g)), cw_, chh,
                                       boxstyle="round,pad=0,rounding_size=0.9", fc=col, ec="none", alpha=0.25 + 0.6 * v))
    xd = x0 + br * (cw_ + g) - g / 2
    a.plot([xd, xd], [y0 - 3, y0 + nr * (chh + g) + 2], color=INK, lw=0.9, ls=(0, (2, 1.5)))
    # MDL by period (grey steps) and harmonized MDL* (single blue line)
    gx0, gx1, gb = 70, 98, y0 + 4
    a.plot([gx0, gx0], [gb, gb + 32], color=LINE, lw=0.8); a.plot([gx0, gx1], [gb, gb], color=LINE, lw=0.8)
    xm = gx0 + 0.6 * (gx1 - gx0)
    a.plot([gx0, xm, xm, gx1], [gb + 8, gb + 8, gb + 22, gb + 22], color=GREY, lw=1.3)
    a.plot([gx0, gx1], [gb + 25, gb + 25], color=BLUE, lw=2.0, solid_capstyle="round")
    a.plot([xm, xm], [gb - 2, gb + 32], color=INK, lw=0.7, ls=(0, (2, 1.5)))
    a.text((gx0 + gx1) / 2, gb + 34, "MDL", ha="center", va="bottom", fontsize=6.3, color=GREY)


def ic_base(a, ym):
    tip = (84, ym / 2)
    starts = [(10, ym * 0.88), (4, ym * 0.68), (14, ym * 0.50), (6, ym * 0.32), (12, ym * 0.12)]
    for k, (s, col) in enumerate(zip(starts, PAL)):
        strand(a, s, tip, 5.2 if k % 2 else 4.4, col, bend=0.45, c1dy=(tip[1] - s[1]) * -0.15)
    a.add_patch(Circle(tip, 3.0, fc="white", ec=NAVY, lw=1.3, zorder=5))
    a.add_patch(Circle(tip, 1.2, fc=NAVY, ec="none", zorder=6))
    a.text(tip[0] + 5, tip[1], "min Q", ha="left", va="center", fontsize=6.3, color=GREY)


def ic_nfac(a, ym):
    cols = [14, 50, 86]
    lv = [[0.25, 0.55, 0.85], [0.18, 0.40, 0.62, 0.86], [0.12, 0.30, 0.48, 0.66, 0.86]]
    par = [None, [0, 0, 1, 2], [0, 1, 1, 2, 3]]
    colmap = [[0, 2, 4], [0, 1, 2, 4], [0, 1, 1, 2, 4]]
    yb = 9
    pts = [[(cols[i], yb + v * (ym - yb - 4)) for v in l] for i, l in enumerate(lv)]
    for i in (1, 2):
        for j, (x, y) in enumerate(pts[i]):
            px, py = pts[i - 1][par[i][j]]
            split = par[i].count(par[i][j]) > 1
            t = np.linspace(0, 1, 60)
            xx = px + (x - px) * t; yy = py + (y - py) * (3 * t ** 2 - 2 * t ** 3)
            a.plot(xx, yy, color=PAL[colmap[i][j]], lw=2.2 if split else 1.3, alpha=0.95 if split else 0.55,
                   solid_capstyle="round", zorder=2)
    for i, l in enumerate(pts):
        for j, (x, y) in enumerate(l):
            a.add_patch(Circle((x, y), 2.6, fc=PAL[colmap[i][j]], ec="white", lw=0.8, zorder=4))
    for i, lab in enumerate(["p", "p + 1", "p + 2"]):
        a.text(cols[i], 1, lab, ha="center", va="bottom", fontsize=6.3, color=GREY, style="italic")


def ic_err(a, ym):
    tip = (88, ym * 0.5)
    for k, f in enumerate(np.linspace(-1, 1, 8)):
        dy = f * ym * 0.30
        strand(a, (12 - 4 * abs(f), ym * 0.5 + dy), (tip[0] - 2, tip[1] + f * ym * 0.12), 2.2,
               PAL[k % 5], bend=0.5, alpha=(0.25, 0.45), z=2)
    strand(a, (10, ym * 0.5), tip, 5.0, NAVY, bend=0.5, z=4)
    a.plot([tip[0] + 4, tip[0] + 4], [tip[1] - ym * 0.16, tip[1] + ym * 0.16], color=INK, lw=1.0)
    for s in (-1, 1):
        a.plot([tip[0] + 2.5, tip[0] + 5.5], [tip[1] + s * ym * 0.16] * 2, color=INK, lw=1.0)


def ic_res(a, ym):
    h = np.array([0.95, 0.30, 0.62, 0.12, 0.80, 0.22, 0.45, 0.08, 0.55, 0.18])
    bw, g, x0, yb = 4.6, 1.6, 4, 6
    for k, v in enumerate(h):
        a.add_patch(FancyBboxPatch((x0 + k * (bw + g), yb), bw, v * (ym - yb - 6), boxstyle="round,pad=0,rounding_size=1.0",
                                   fc=PAL[[4, 3, 2, 1, 0][k % 5]], ec="none"))
    a.plot([x0 - 1, x0 + 10 * (bw + g)], [yb, yb], color=LINE, lw=0.8)
    # share of one species among the factors (stacked bar)
    sx, sw = 78, 9; fr = [0.42, 0.25, 0.15, 0.10, 0.08]; y = yb
    for f, col in zip(fr, PAL[::-1]):
        hh = f * (ym - yb - 6)
        a.add_patch(plt.Rectangle((sx, y), sw, hh - 0.8, fc=col, ec="none")); y += hh
    a.text(sx + sw + 2.5, yb + (ym - yb - 6) / 2, "%", ha="left", va="center", fontsize=6.5, color=GREY)


def ic_ts(a, ym):
    x = np.linspace(4, 96, 120); xd = 58
    base = ym * 0.72 - 0.30 * (x - 4) * ym / 100
    sp = base + rng.normal(0, ym * 0.035, len(x))
    fac = base - ym * 0.18 + rng.normal(0, ym * 0.035, len(x)) - np.where(x > xd, ym * 0.16, 0)
    a.plot(x, sp, color=TEAL, lw=1.0, alpha=0.9)
    a.plot(x, fac, color=NAVY, lw=1.0, alpha=0.9)
    a.plot([xd, xd], [2, ym - 2], color=INK, lw=0.9, ls=(0, (2, 1.5)))
    for xs, ys, col in ((x, sp, TEAL), (x, fac, NAVY)):
        for m in (xs <= xd, xs > xd):
            cf = np.polyfit(xs[m], ys[m], 1); a.plot(xs[m], np.polyval(cf, xs[m]), color=col, lw=2.0, solid_capstyle="round")
    a.text(97, sp[-1] + ym * 0.06, "species", ha="right", va="bottom", fontsize=6.3, color=TEAL)
    a.text(97, fac[-1] - ym * 0.07, "factor", ha="right", va="top", fontsize=6.3, color=NAVY)


cards = [
    ("Data", ic_data, [("uncertainty or MDL + EF input", False),
                       ("categories, missing values, DN-PMF", False),
                       ("harmonized MDLs and uncertainties\nacross known dates", True)]),
    ("Base runs", ic_base, [("LS-NMF, WS-NMF ported from ESAT", False),
                            ("random starts, robust mode", False),
                            ("polishing to the minimum of Q", True)]),
    ("Number of factors", ic_nfac, [("composite index of 13 criteria", True),
                                    ("robustness to the family weights", True),
                                    ("genealogy, cross-validation", True)]),
    ("Error estimation", ic_err, [("bootstrap, DISP, BS-DISP", False),
                                  ("EVLS intervals of contributions", True)]),
    ("Results", ic_res, [("profiles, contributions, residuals", False),
                         ("Fpeak, constraints, rolling PMF", False),
                         ("comparison with PMF 5.0 output", True)]),
    ("Time series", ic_ts, [("trends with autocorrelated errors", True),
                            ("step test at known dates", True),
                            ("check against measured species", True)]),
]

W, H = 7.0, 4.95
fig = plt.figure(figsize=(W, H))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")
cw, ch, gx, hh = 2.14, 2.06, 0.19, 0.30
x0 = (W - 3 * cw - 2 * gx) / 2
rows_y = [H - 0.04 - ch, H - 0.04 - 2 * ch - 0.30]
iw, ih = cw - 0.36, 0.86
FS = 7.0
for i, (name, draw, items) in enumerate(cards):
    r, c = divmod(i, 3)
    x = x0 + c * (cw + gx); y = rows_y[r]
    ax.add_patch(FancyBboxPatch((x, y), cw, ch, boxstyle="round,pad=0,rounding_size=0.06", fc="white", ec=LINE, lw=0.8))
    ax.add_patch(FancyBboxPatch((x, y + ch - hh), cw, hh, boxstyle="round,pad=0,rounding_size=0.06", fc=NAVY, ec=NAVY, lw=0))
    ax.add_patch(plt.Rectangle((x, y + ch - hh), cw, 0.12, fc=NAVY, ec=NAVY, lw=0))
    ax.add_patch(plt.Circle((x + 0.17, y + ch - hh / 2), 0.105, fc="white", ec="none"))
    ax.text(x + 0.17, y + ch - hh / 2 - 0.004, str(i + 1), ha="center", va="center", fontsize=8, weight="bold", color=NAVY)
    ax.text(x + 0.34, y + ch - hh / 2 - 0.004, name, ha="left", va="center", fontsize=9, weight="bold", color="white")
    # symbol on a pale panel
    py = y + ch - hh - 0.08 - ih
    ax.add_patch(FancyBboxPatch((x + 0.08, py), cw - 0.16, ih, boxstyle="round,pad=0,rounding_size=0.05", fc=PALE, ec="none"))
    ia = icon_axes(fig, x + 0.18, py + 0.03, iw, ih - 0.06, W, H)
    draw(ia, 100 * (ih - 0.06) / iw)
    # items
    yy = py - 0.15
    for txt, new in items:
        col = BLUE if new else GREY
        ax.add_patch(plt.Circle((x + 0.15, yy), 0.036, fc=col if new else "white", ec=col, lw=0.9))
        two = "\n" in txt
        ax.text(x + 0.25, yy + (0.055 if two else 0), txt, ha="left", va="top" if two else "center", fontsize=FS,
                color=INK if new else GREY, weight="bold" if new else "normal", linespacing=1.15)
        yy -= 0.33 if two else 0.21
    if c < 2:
        ax.add_patch(FancyArrowPatch((x + cw + 0.03, y + ch / 2), (x + cw + gx - 0.03, y + ch / 2),
                                     arrowstyle="-|>", mutation_scale=10, color=TEAL, lw=1.5))
# from card 3 to card 4
xa = x0 + 2 * cw + 2 * gx + cw / 2; xb = x0 + cw / 2
ya = rows_y[0] - 0.03; yb = rows_y[1] + ch + 0.03; ym = (ya + yb) / 2
ax.plot([xa, xa, xb], [ya, ym, ym], color=TEAL, lw=1.5, solid_capstyle="round", solid_joinstyle="round")
ax.add_patch(FancyArrowPatch((xb, ym + 0.01), (xb, yb), arrowstyle="-|>", mutation_scale=10, color=TEAL, lw=1.5))
# legend
yl = 0.13
ax.add_patch(plt.Circle((x0 + 0.1, yl), 0.038, fc=BLUE, ec=BLUE))
ax.text(x0 + 0.2, yl, "added in unde", fontsize=FS, va="center", color=INK, weight="bold")
ax.add_patch(plt.Circle((x0 + 1.45, yl), 0.038, fc="white", ec=GREY, lw=0.9))
ax.text(x0 + 1.55, yl, "as in EPA PMF 5.0 or ESAT", fontsize=FS, va="center", color=GREY)
os.makedirs(OUT, exist_ok=True)
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(OUT, f"fig1_workflow.{ext}"), dpi=600)
print("ok")
