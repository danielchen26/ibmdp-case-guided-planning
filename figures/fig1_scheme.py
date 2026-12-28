#!/usr/bin/env python3
r"""Regenerate main Figure 1, the IBMDP workflow schematic (single-column 4x1).

Canvas is sized to the exact RSC \columnwidth (245.9 pt wide), so \includegraphics
at width=\columnwidth applies scale 1.0 and every font size below is a literal
on-page point size.  All lettering is vector Arial; the four line-art icons
(molecule, petri dish, mouse, monkey) are reused from figures/art/.

Usage:
  python3 figures/fig1_scheme.py --art figures/art --out "paper/Digital Discovery/ibmdp-rsc-submission-pathA/figs/IBMDP_scheme"
  python3 figures/fig1_scheme.py --art figures/art --out path/to/IBMDP_scheme --png
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import rcParams
from matplotlib.lines import Line2D
from matplotlib.patches import Ellipse, FancyArrowPatch, FancyBboxPatch

# TrueType (42) avoids Type 3 bitmap font subsets flagged by publisher preflight.
rcParams["pdf.fonttype"] = 42
rcParams["ps.fonttype"] = 42
rcParams["font.family"] = "sans-serif"
rcParams["font.sans-serif"] = ["Arial", "Helvetica", "DejaVu Sans"]
rcParams["mathtext.fontset"] = "custom"
rcParams["mathtext.rm"] = "Arial"
rcParams["mathtext.it"] = "Arial:italic"
rcParams["mathtext.bf"] = "Arial:bold"

# Exact RSC \columnwidth = (18.0 cm - 0.65 cm) / 2 = 8.675 cm = 245.905 pt
W_PT = 245.9
LEFT_GUT = 25.0    # carries the red feedback arrow and its 8.4 pt label
RIGHT_MARG = 2.0
TOP_MARG = 2.5
BOT_MARG = 2.5
GUTY = 12.5        # vertical gap between stacked panels for downward arrows
PW = W_PT - LEFT_GUT - RIGHT_MARG  # 218.9 pt
PH = 112.0
H_PT = TOP_MARG + BOT_MARG + 4 * PH + 3 * GUTY  # 490.5 pt

PX = LEFT_GUT
# Bottom y-coordinates of panels (a), (b), (c), (d) from top to bottom
PY = [
    H_PT - TOP_MARG - PH,
    H_PT - TOP_MARG - 2 * PH - GUTY,
    H_PT - TOP_MARG - 3 * PH - 2 * GUTY,
    BOT_MARG,
]

INK, ACCENT, PROXY = "#1F2933", "#8B1A1A", "#2E4057"
FRAME, FILL = "#B8C2CC", "#F7F9FB"
FS_TITLE = 8.8
FS_LABEL = 7.6
FS_CONN = 7.2
FS_TIER = 8.4
FS_MATH = 9.4    # 0.7 * 9.4 = 6.58 pt subscripts
FS_SYM = 7.8     # non-subscript math labels
FS_LOOP = 8.4


def fx(p):
    return p / W_PT


def fy(p):
    return p / H_PT


# ---- primitives, all in literal page points ----------------------------------
def panel(fig, row, title):
    x, y = PX, PY[row]
    fig.patches.append(FancyBboxPatch(
        (fx(x), fy(y)), fx(PW), fy(PH),
        boxstyle="round,pad=0,rounding_size=0.012",
        transform=fig.transFigure, facecolor=FILL, edgecolor=FRAME,
        linewidth=0.65, zorder=1))
    fig.text(fx(x + 7), fy(y + PH - 10.5), title, ha="left", va="center",
             fontsize=FS_TITLE, color=INK, weight="bold", zorder=4)
    return x, y


def connective(x, y, s):
    fig.text(fx(x + PW / 2), fy(y + 7.5), s, ha="center", va="center",
             fontsize=FS_CONN, color=PROXY, style="italic", zorder=4)


def label(x, y, s, fs=FS_LABEL, ha="center", va="center", color=INK, **kw):
    return fig.text(fx(x), fy(y), s, ha=ha, va=va, fontsize=fs, color=color,
                    zorder=4, **kw)


def box(x, y, w, h, s, fs=FS_MATH, fc="white", ec=INK, tc=INK, lw=0.75):
    fig.patches.append(FancyBboxPatch(
        (fx(x - w / 2), fy(y - h / 2)), fx(w), fy(h),
        boxstyle="round,pad=0,rounding_size=0.010",
        transform=fig.transFigure, facecolor=fc, edgecolor=ec,
        linewidth=lw, zorder=3))
    label(x, y, s, fs=fs, color=tc)


def arrow(x0, y0, x1, y1, lw=1.15, color=INK, hw=2.3, hl=4.0, z=2):
    fig.patches.append(FancyArrowPatch(
        (fx(x0), fy(y0)), (fx(x1), fy(y1)), transform=fig.transFigure,
        arrowstyle=f"-|>,head_width={hw},head_length={hl}",
        linewidth=lw, color=color, shrinkA=0, shrinkB=0, zorder=z))


def seg(xs, ys, lw=0.65, color=INK, ls="-", z=2, alpha=1.0):
    fig.add_artist(Line2D([fx(v) for v in xs], [fy(v) for v in ys],
                          transform=fig.transFigure, color=color, linewidth=lw,
                          linestyle=ls, alpha=alpha, solid_joinstyle="miter",
                          zorder=z))


def dots(cx, cy, n=3, gap=3.2, r=0.6, color=PROXY):
    for k in range(n):
        fig.patches.append(Ellipse((fx(cx), fy(cy - k * gap)),
                                   width=fx(2 * r), height=fy(2 * r),
                                   transform=fig.transFigure, facecolor=color,
                                   edgecolor="none", zorder=3))


def art(fig, path, cx, cy, w):
    src = plt.imread(path)
    ih, iw = src.shape[:2]
    cov = 1.0 - src[..., :3].max(axis=-1)
    if src.shape[2] == 4:
        cov = cov * src[..., 3]
    img = np.dstack([np.zeros_like(cov)] * 3 + [cov])
    h = w * ih / iw
    ax = fig.add_axes((fx(cx - w / 2), fy(cy - h / 2), fx(w), fy(h)), zorder=3)
    ax.imshow(img, interpolation="none")
    ax.set_axis_off()
    ax.patch.set_alpha(0)
    return h, 72.0 * iw / w


# ---- the four panels ---------------------------------------------------------
def panel_a(fig, artdir):
    x, y = panel(fig, 0, "(a)  One candidate, a menu of assays")
    dpis = {}
    mh, dpis["molecule"] = art(
        fig, os.path.join(artdir, "molecule.png"), x + 50, y + PH / 2 + 6, 70)
    label(x + 50, y + PH / 2 + 6 - mh / 2 - 8.5, "drug candidate",
          fs=FS_LABEL, color=PROXY)

    rows = (
        ("petri.png", 22, "$\\mathit{in\\ vitro}$ proxies", "\\$"),
        ("mouse.png", 28, "rodent $\\mathit{in\\ vivo}$", "\\$\\$\\$"),
        ("monkey.png", 22, "primate", "\\$\\$\\$\\$\\$"),
    )
    ytop = y + PH - 29.0
    for i, (fn, w, name, tier) in enumerate(rows):
        cy = ytop - i * 26.5
        _, dpis[fn[:-4]] = art(fig, os.path.join(artdir, fn), x + 116, cy, w)
        label(x + 136, cy + 5.0, name, fs=8.0, ha="left")
        label(x + 136, cy - 5.2, tier, fs=FS_TIER, ha="left", color=ACCENT)
    connective(x, y, "Which assay batch next, or stop?")
    return dpis


def panel_b(fig):
    x, y = panel(fig, 1, "(b)  Implicit belief over historical analogs")
    cw = (33.0, 12.0, 72.0, 12.0)   # total = 129 pt (x+7 to x+136)
    rh = (14.5, 11.5, 15.0, 11.5)   # total = 52.5 pt
    x0, ytop = x + 7.0, y + PH - 25.0
    xs = [x0]
    for w in cw:
        xs.append(xs[-1] + w)
    ys = [ytop]
    for h in rh:
        ys.append(ys[-1] - h)
    for gx in xs:
        seg([gx, gx], [ys[0], ys[-1]], lw=0.55, color="#8A96A3", z=3)
    for gy in ys:
        seg([xs[0], xs[-1]], [gy, gy], lw=0.55, color="#8A96A3", z=3)
    mid = lambda a, b: (a + b) / 2
    label(mid(xs[2], xs[3]), mid(ys[0], ys[1]), "features", fs=FS_LABEL, color=INK)
    label(mid(xs[1], xs[2]), mid(ys[0], ys[1]), "…", fs=FS_LABEL, color=PROXY)
    label(mid(xs[3], xs[4]), mid(ys[0], ys[1]), "…", fs=FS_LABEL, color=PROXY)
    label(mid(xs[0], xs[1]), mid(ys[1], ys[2]), "…", fs=FS_LABEL, color=PROXY)
    label(mid(xs[0], xs[1]), mid(ys[2], ys[3]), "records", fs=FS_LABEL, color=INK)
    label(mid(xs[2], xs[3]), mid(ys[2], ys[3]),
          "$\\Delta S(a, D_s)$", fs=FS_MATH, color=ACCENT)
    label(mid(xs[0], xs[1]), mid(ys[3], ys[4]), "…", fs=FS_LABEL, color=PROXY)

    kx0, kw, kb, kh = x + 145.0, 66.0, ys[-1] + 9.0, 30.0
    pts = [(0.00, 0.03), (0.12, 0.08), (0.26, 0.28), (0.38, 0.66),
           (0.50, 1.00), (0.62, 0.66), (0.74, 0.28), (0.88, 0.08), (1.00, 0.03)]
    seg([kx0 + u * kw for u, _ in pts], [kb + v * kh for _, v in pts],
        lw=1.1, color=PROXY, z=3)
    seg([kx0, kx0 + kw], [kb, kb], lw=0.55, color="#8A96A3", z=3)
    label(kx0 + kw / 2, kb + kh + 7.5, "weight $w$", fs=FS_LABEL, color=PROXY)
    label(kx0 + kw / 2, kb - 8.5, "distance to\ncandidate", fs=FS_CONN,
          color=PROXY, linespacing=1.15)
    label(x + PW / 2, y + 21.0,
          "records reweighted via Bayes' rule; no simulator",
          fs=FS_CONN, color=INK)
    connective(x, y, "A weighted analog supplies the next state.")


def panel_c(fig):
    x, y = panel(fig, 2, "(c)  Ensemble MCTS with progressive widening")
    cx = x + 114.0
    yr, ya, ys_, yd, yt = y + 85.5, y + 67.5, y + 48.5, y + 34.0, y + 20.0
    box(cx, yr, 30, 13, "$s_0$")
    acts = ((-74, "$a_1$", INK), (-30, "$a_2$", INK), (52, "$a_n$", ACCENT))
    for dx, s, col in acts:
        seg([cx, cx + dx], [yr - 6.5, ya + 4.5], lw=0.65, color=col, z=2)
        fig.patches.append(Ellipse((fx(cx + dx), fy(ya)),
                                   width=fx(8.4), height=fy(8.4),
                                   transform=fig.transFigure, facecolor="white",
                                   edgecolor=col, linewidth=0.75, zorder=3))
        label(cx + dx + 11.5, ya, s, fs=FS_MATH, color=col)
    label(cx + 12, ya, "…", fs=FS_LABEL, color=PROXY)
    kids = (
        (-74, 30, "$s_{11}$", INK, "white"),
        (-30, 30, "$s_{12}$", INK, "white"),
        (52, 82, "$s_{1n}\\!=\\!s_0 \\oplus \\Delta S$", ACCENT, "#FBF0F0"),
    )
    for dx, w, s, col, fc in kids:
        seg([cx + dx, cx + dx], [ya - 4.2, ys_ + 6.5], lw=0.65, color=col, z=2)
        box(cx + dx, ys_, w, 13, s, fs=FS_MATH, ec=col, tc=col, fc=fc)
    for dx in (-74, -30, 52):
        seg([cx + dx, cx + dx], [ys_ - 6.5, yd + 6.5], lw=0.55, color=PROXY, z=2, ls=":")
        dots(cx + dx, yd + 4.8, gap=2.5)
    arrow(cx, yd + 1.5, cx, yt + 6.5, lw=0.95, hw=2.1, hl=3.5)
    box(cx, yt, 68, 13, "terminal state", fs=7.4)
    label(x + 7.0, yr, "independently\nseeded runs", ha="left", fs=FS_CONN,
          color=PROXY, linespacing=1.18)
    connective(x, y, "Each run returns one cost vs. tolerance front.")


def panel_d(fig):
    x, y = panel(fig, 3, "(d)  Plurality vote, then act or stop")
    ax = fig.add_axes((fx(x + 21.0), fy(y + 26.0), fx(86.0), fy(66.0)), zorder=3)
    base = [(0.03, 0.97), (0.17, 0.74), (0.33, 0.56), (0.52, 0.41),
            (0.72, 0.29), (0.96, 0.22)]
    for sx, sy in ((-0.02, 0.05), (0.05, -0.04), (-0.05, -0.07),
                   (0.08, 0.07), (0.02, -0.10)):
        ax.plot([p[0] + sx for p in base], [p[1] + sy for p in base],
                "-", color=PROXY, lw=0.55, alpha=0.35, zorder=2)
    ax.plot([p[0] for p in base], [p[1] for p in base], "-.", color=PROXY,
            lw=1.25, zorder=4)
    ax.plot([p[0] for p in base], [p[1] for p in base], "o", ms=2.2,
            color=PROXY, mec="white", mew=0.3, zorder=5)
    eps = base[3][1]
    ax.axhline(eps, ls=":", lw=0.65, color=ACCENT, zorder=3)
    ax.plot([base[3][0]], [eps], "o", ms=4.0, color=ACCENT, mec="white",
            mew=0.5, zorder=6)
    ax.text(1.0, eps + 0.05, "$\\epsilon$", fontsize=8.2, color=ACCENT,
            ha="right", va="bottom")
    ax.set_xlim(-0.04, 1.06)
    ax.set_ylim(0.05, 1.12)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel("batch cost", fontsize=7.4, color=INK, labelpad=1.5)
    ax.set_ylabel("uncertainty", fontsize=7.4, color=INK, labelpad=2.0)
    ax.patch.set_alpha(0)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_linewidth(0.65)
        ax.spines[sp].set_color(INK)

    tx = x + 116.5
    label(tx, y + 84.5, "plurality vote across\nruns gives MLASP",
          ha="left", fs=7.3, color=PROXY, linespacing=1.22)
    label(tx, y + 61.5, "$H(s) \\leq \\epsilon$ and $L(s) \\geq \\tau$:",
          ha="left", fs=7.5, color=ACCENT)
    label(tx + 4, y + 50.5, "stop testing", ha="left", fs=7.4)
    label(tx, y + 36.0, "otherwise:", ha="left", fs=FS_SYM, color=ACCENT)
    label(tx + 4, y + 25.5, "run the batch", ha="left", fs=7.4)
    connective(x, y, "Measured outcomes feed back as new evidence.")


# ---- assembly ----------------------------------------------------------------
if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--art", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--png", action="store_true", help="Also write a 300 dpi PNG preview.")
    a = ap.parse_args()

    fig = plt.figure(figsize=(W_PT / 72.0, H_PT / 72.0))
    dpis = panel_a(fig, a.art)
    panel_b(fig)
    panel_c(fig)
    panel_d(fig)

    # Downward flow arrows: (a) -> (b) -> (c) -> (d)
    xmid = PX + PW / 2
    for r in range(3):
        arrow(xmid, PY[r] - 1.5, xmid, PY[r + 1] + PH + 1.5, lw=1.15, color=INK)

    # Feedback loop along left gutter: out left of (d), up margin, into left of (a)
    x_loop = 14.5
    y_d_mid = PY[3] + PH / 2
    y_a_mid = PY[0] + PH / 2
    seg([PX - 1.2, x_loop, x_loop], [y_d_mid, y_d_mid, y_a_mid],
        lw=1.25, color=ACCENT, z=3)
    arrow(x_loop, y_a_mid, PX - 1.2, y_a_mid, lw=1.25, color=ACCENT, z=3)
    fig.text(fx(6.2), fy((y_d_mid + y_a_mid) / 2),
             "measured outcomes update state",
             rotation=90, ha="center", va="center",
             fontsize=FS_LOOP, color=ACCENT, style="italic", weight="semibold")

    fig.savefig(a.out + ".pdf")
    if a.png:
        fig.savefig(a.out + ".png", dpi=300)
    plt.close(fig)
    print(f"wrote {a.out}.pdf at {W_PT} x {H_PT} pt (include at width=\\columnwidth for scale 1.0)")
    print(f"  panels {PW:.1f} x {PH:.1f} pt each")
    for k, v in dpis.items():
        print(f"  art {k:9s} placed at {v:5.0f} effective dpi")
    print(f"  smallest text on canvas: {FS_MATH * 0.7:.2f} pt (subscripts), "
          f"{FS_CONN:.1f} pt (connectives), {FS_LOOP:.1f} pt (feedback label)")
