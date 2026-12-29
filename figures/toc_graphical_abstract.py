#!/usr/bin/env python3
r"""Regenerate the RSC table-of-contents graphical abstract (8 cm x 4 cm).

Purpose-built TOC entry drawn at exact RSC print dimensions (8.0 cm x 4.0 cm)
so \includegraphics applies scale 1.0 and every font size below is a literal
on-page point size (smallest type is 6.0 pt, vector Arial TrueType).

The upper row summarizes what IBMDP consumes and produces in a closed-loop
workflow.  The lower panel plots the percentage of first-batch plans selecting
the decisive in vivo k_puu assay against terminal uncertainty tolerance
epsilon (matching main-text Figure 3), read from the RELEASED SURROGATE sweep
CSV so the graphic is reproducible from public files.

Usage:
  python3 figures/toc_graphical_abstract.py \
      --results data/cns220_synthetic_ibmdp_results.csv \
      --out "paper/Digital Discovery/ibmdp-rsc-submission-pathA/figs/TOCScheme"
  python3 figures/toc_graphical_abstract.py --results ... --out ... --png
"""
import argparse
import csv
import statistics
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import rcParams
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

# TrueType (42), not matplotlib's default Type 3 -- Type 3 subsets propagate into
# the compiled PDF and are flagged by publisher preflight.
rcParams["pdf.fonttype"] = 42
rcParams["ps.fonttype"] = 42
rcParams["font.family"] = "sans-serif"
rcParams["font.sans-serif"] = ["Arial", "Helvetica", "DejaVu Sans"]
rcParams["mathtext.default"] = "regular"
rcParams["mathtext.fontset"] = "custom"
rcParams["mathtext.rm"] = "Arial"
rcParams["mathtext.it"] = "Arial:italic"
rcParams["mathtext.bf"] = "Arial:bold"
rcParams["axes.linewidth"] = 0.6
rcParams["xtick.major.size"] = 2.0
rcParams["ytick.major.size"] = 2.0
rcParams["xtick.major.width"] = 0.6
rcParams["ytick.major.width"] = 0.6

CM = 1 / 2.54
W_CM, H_CM = 8.0, 4.0            # RSC TOC box; \includegraphics[width=8cm]

INK = "#1F2933"
ACCENT = "#8B1A1A"
PROXY = "#2E4057"


def level_stats(path):
    """Per-on-grid-tolerance median first-batch cost and k_puu selection rate."""
    by_cost = defaultdict(list)
    by_kpuu = defaultdict(list)
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            e = float(r["eps"])
            if float("%.1f" % e) == e:
                k = round(e, 1)
                by_cost[k].append(float(r["cost"]))
                by_kpuu[k].append(r["uses_kpuu"].strip().lower() == "true")
    xs = sorted(by_cost)
    meds = [statistics.median(by_cost[e]) for e in xs]
    pcts = [100.0 * sum(by_kpuu[e]) / len(by_kpuu[e]) for e in xs]
    ns = [len(by_cost[e]) for e in xs]
    return xs, meds, pcts, ns


def box(fig, x, y, w, h, text, fc, ec, fs=6.3, tc=INK):
    fig.patches.append(FancyBboxPatch(
        (x, y), w, h, boxstyle="round,pad=0.004,rounding_size=0.012",
        transform=fig.transFigure, facecolor=fc, edgecolor=ec,
        linewidth=0.7, zorder=2))
    fig.text(x + w / 2, y + h / 2, text, transform=fig.transFigure,
             ha="center", va="center", fontsize=fs, color=tc,
             linespacing=1.22, zorder=3)


def arrow(fig, x0, x1, y):
    fig.patches.append(FancyArrowPatch(
        (x0, y), (x1, y), transform=fig.transFigure,
        arrowstyle="-|>,head_width=1.6,head_length=3.0",
        linewidth=0.9, color=INK, shrinkA=0, shrinkB=0, zorder=2))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--png", action="store_true", help="Also write a 600 dpi PNG preview.")
    a = ap.parse_args()

    xs, meds, pcts, ns = level_stats(a.results)

    fig = plt.figure(figsize=(W_CM * CM, H_CM * CM))

    # ---- top row: what goes in, what comes out ------------------------------
    ytop, hbox = 0.790, 0.190
    box(fig, 0.020, ytop, 0.255, hbox,
        "Historical assay\noutcomes\n(no simulator)", "#EDF1F5", INK)
    arrow(fig, 0.283, 0.337, ytop + hbox / 2)
    box(fig, 0.345, ytop, 0.255, hbox,
        "Implicit Bayesian\nbelief over\nanalogs", "#DCE6EF", INK)
    arrow(fig, 0.608, 0.662, ytop + hbox / 2)
    box(fig, 0.670, ytop, 0.255, hbox,
        "Ensemble MCTS\nplans the next\nassay batch", "#F4E3E3", ACCENT,
        tc=ACCENT)

    yloop, xloop = ytop - 0.056, 0.968
    fig.add_artist(Line2D([0.925, xloop, xloop, 0.1475],
                          [ytop + hbox / 2, ytop + hbox / 2, yloop, yloop],
                          transform=fig.transFigure, color=INK, linewidth=0.7,
                          solid_joinstyle="miter", zorder=2))
    fig.patches.append(FancyArrowPatch(
        (0.1475, yloop), (0.1475, ytop - 0.004), transform=fig.transFigure,
        arrowstyle="-|>,head_width=1.7,head_length=3.2",
        linewidth=0.7, color=INK, shrinkA=0, shrinkB=0, zorder=2))
    fig.text(0.56, yloop, "measured outcome updates the belief",
             ha="center", va="center", fontsize=6.0, color=INK, style="italic",
             zorder=3, bbox=dict(boxstyle="square,pad=0.16", facecolor="white",
                                 edgecolor="none"))

    # ---- lower panel: strategy shift curve (matches main-text Figure 3) -----
    ax = fig.add_axes((0.200, 0.205, 0.775, 0.445))
    ax.plot(xs, pcts, "-", color=PROXY, linewidth=1.1, zorder=3)
    ax.plot(xs[1:], pcts[1:], "o", ms=2.6, color=PROXY, mec="white",
            mew=0.35, zorder=4)
    ax.plot([xs[0]], [pcts[0]], "o", ms=4.5, color=ACCENT, mec="white",
            mew=0.5, zorder=5)

    ax.text(0.065, 86,
            f"{pcts[0]:.0f}%: confirm $\\mathit{{in\\ vivo}}$ (\\${meds[0]:,.0f})",
            fontsize=6.1, color=ACCENT, va="center", ha="left")
    ax.text(0.285, 29,
            f"shift to $\\mathit{{in\\ vitro}}$ proxies\n(\\$800 first batch)",
            fontsize=6.0, color=PROXY, va="bottom", ha="left", linespacing=1.2)
    ax.annotate("", xy=(0.24, 10.5), xytext=(0.30, 26.5),
                arrowprops=dict(arrowstyle="-|>,head_width=0.18,head_length=0.3",
                                color=PROXY, lw=0.6),
                zorder=3)

    ax.set_xlim(-0.05, 1.05)
    ax.set_ylim(-4, 104)
    ax.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_yticks([0, 50, 100])
    ax.set_yticklabels(["0%", "50%", "100%"])
    ax.tick_params(axis="both", labelsize=6.0, pad=1.5)
    ax.set_xlabel(r"terminal uncertainty tolerance $\epsilon$",
                  fontsize=6.4, labelpad=1.2)
    ax.set_ylabel(r"first-batch $\mathit{in\ vivo}$" + "\n" + r"$k_{\mathrm{puu}}$ plans",
                  fontsize=6.3, labelpad=1.8, linespacing=1.15)
    ax.grid(axis="y", linestyle=":", linewidth=0.35, color="gray", alpha=0.55)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)

    fig.savefig(a.out + ".pdf")
    if a.png:
        fig.savefig(a.out + ".png", dpi=600)
    plt.close(fig)
    print(f"wrote {a.out}.pdf at {W_CM} x {H_CM} cm")
    print(f"  levels {xs}")
    print(f"  k_puu % {[round(p, 1) for p in pcts]}")
    print(f"  medians {meds}")
    print(f"  contributing compounds {ns}")
    print("  smallest type on the canvas: 6.0 pt (axis ticks, loop caption)")


if __name__ == "__main__":
    main()
