"""Logo of unde (working title): full logo, symbol, small icon, hex sticker, as SVG.
Text is converted to outlines (Poppins, SIL Open Font License) so the files need no fonts."""
import math
from fontTools.ttLib import TTFont
from fontTools.pens.svgPathPen import SVGPathPen
from fontTools.pens.transformPen import TransformPen
from fontTools.pens.boundsPen import BoundsPen

FD = "/usr/share/fonts/truetype/google-fonts/"
NAVY, BLUE, TEAL, TEAL2, INK = "#1b4a78", "#2a6aa0", "#2b8a99", "#36a3a0", "#1c3d63"


def text_path(txt, font_file, size, x, y, tracking=0.0):
    """SVG path data of txt with baseline at (x, y); returns (d, width)."""
    f = TTFont(font_file); gs = f.getGlyphSet(); cmap = f.getBestCmap()
    upm = f["head"].unitsPerEm; s = size / upm
    pen = SVGPathPen(gs); cx = 0.0
    for ch in txt:
        g = cmap[ord(ch)]
        tp = TransformPen(pen, (s, 0, 0, -s, x + cx, y))
        gs[g].draw(tp)
        cx += gs[g].width * s + tracking * size
    return pen.getCommands(), cx - tracking * size


def ribbon(x0, y0, w0, tip, c1=0.45, c2=0.55, bend=0.0):
    """Filled ribbon of half-width w0 at the start, tapering to the tip."""
    tx, ty = tip; L = tx - x0
    a1 = (x0 + c1 * L, y0 + bend); a2 = (tx - c2 * L, ty)
    top = f"M{x0:.1f},{y0 - w0:.1f} C{a1[0]:.1f},{a1[1] - w0:.1f} {a2[0]:.1f},{a2[1] - w0 * 0.15:.1f} {tx:.1f},{ty:.1f}"
    bot = f" C{a2[0]:.1f},{a2[1] + w0 * 0.15:.1f} {a1[0]:.1f},{a1[1] + w0:.1f} {x0:.1f},{y0 + w0:.1f}"
    # rounded start cap
    cap = f" A{w0:.1f},{w0:.1f} 0 0 1 {x0:.1f},{y0 - w0:.1f} Z"
    return top + bot + cap


def symbol(ox, oy, scale=1.0, n=5, simple=False):
    """Ribbons from the left converging to a point; returns SVG elements and the tip."""
    tip = (ox + 230 * scale, oy + 110 * scale)
    if simple:
        starts = [(0, 22, 15), (14, 80, 15), (0, 140, 15), (14, 198, 15)]
        cols = [TEAL2, TEAL, BLUE, NAVY]
    else:
        starts = [(16, 6, 9.5), (0, 56, 11), (28, 106, 9.5), (6, 156, 11), (22, 206, 9.5)]
        bends = [20, -14, 12, -18, 10]
        cols = [TEAL2, TEAL, BLUE, "#24609a", NAVY]
        starts, cols = starts[:n], cols[:n]
    if simple: bends = [0] * len(starts)
    out = []
    for i, ((dx, y, w), c, b) in enumerate(zip(starts, cols, bends)):
        gid = f"g{abs(hash((ox, oy, scale, simple)))%10000}_{i}"
        x0 = ox + dx * scale
        out.append(f'<linearGradient id="{gid}" gradientUnits="userSpaceOnUse" x1="{x0:.1f}" y1="0" x2="{tip[0]:.1f}" y2="0">'
                   f'<stop offset="0" stop-color="{c}" stop-opacity="{1 if simple else 0.7}"/>'
                   f'<stop offset="0.45" stop-color="{c}" stop-opacity="1"/></linearGradient>')
        out.append(f'<path d="{ribbon(x0, oy + y * scale, w * scale, tip, bend=b * scale)}" fill="url(#{gid})"/>')
    return "\n  ".join(out), tip


def svg(w, h, body, title):
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}" role="img" '
            f'aria-label="{title}">\n  <title>{title}</title>\n  {body}\n</svg>\n')


name = "unde"
tag = "open-source receptor modelling"

# 1. full logo (horizontal)
sym, tip = symbol(20, 25, 1.0)
d1, w1 = text_path(name, FD + "Poppins-Medium.ttf", 150, 282, 178, tracking=0.005)
d2, w2 = text_path(tag, FD + "Poppins-Regular.ttf", 23.5, 286, 222, tracking=0.01)
W = int(286 + max(w1, w2) + 30)
open("unde-logo.svg", "w").write(svg(W, 270, sym + f'\n  <path d="{d1}" fill="{INK}"/>\n  <path d="{d2}" fill="{BLUE}"/>', "unde"))

# 2. symbol alone
sym, _ = symbol(10, 10, 1.0)
open("unde-symbol.svg", "w").write(svg(260, 240, sym, "unde symbol"))

# 3. small icon (favicon): four broad ribbons
sym, _ = symbol(8, 9, 1.0, simple=True)
open("unde-icon.svg", "w").write(svg(250, 240, sym, "unde icon"))

# 4. hex sticker (pointy-top, 2:sqrt(3) like hexSticker)
Wh, Hh = 520, 600
cx, cy, R = Wh / 2, Hh / 2, 290
pts = " ".join(f"{cx + R * math.cos(math.radians(a)):.1f},{cy + R * math.sin(math.radians(a)):.1f}" for a in range(-90, 270, 60))
sym, _ = symbol(cx - 125, 115, 1.08)
d3, w3 = text_path(name, FD + "Poppins-Medium.ttf", 120, 0, 0)
d3, w3 = text_path(name, FD + "Poppins-Medium.ttf", 120, cx - w3 / 2, 470)
body = (f'<polygon points="{pts}" fill="#f7fafc" stroke="{NAVY}" stroke-width="18" stroke-linejoin="round"/>\n  '
        + sym + f'\n  <path d="{d3}" fill="{INK}"/>')
open("unde-hex.svg", "w").write(svg(Wh, Hh, body, "unde hex sticker"))
print("ok", W)
