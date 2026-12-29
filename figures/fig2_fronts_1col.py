#!/usr/bin/env python3
"""Render main-text Figure 2 as a full-column 4x1 single-column PDF.

Aligns illustrative Compounds 1--4 one-to-one with QSAR quadrants Q1--Q4
while keeping the underlying CSV filenames in figures/data/ unchanged:
  Compound 1 (Q1, k_puu = 0.541) <- fig2_panel3_ensemble_tau0.9.csv
  Compound 2 (Q2, k_puu = 0.534) <- fig2_panel2_ensemble_tau0.9.csv
  Compound 3 (Q3, k_puu = 0.640) <- fig2_panel4_ensemble_tau0.9.csv
  Compound 4 (Q4, k_puu = 0.529) <- fig2_panel1_ensemble_tau0.9.csv

Emits a native single-column vector PDF (3.42 in wide x 6.95 in tall) so all
text appears at literal 1.0x print size (>= 6.5 pt) inside the RSC column.
"""
import csv
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.cm as cm
import matplotlib.colors as mcolors
from matplotlib.lines import Line2D

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "figures" / "data"
OUT_PDF = (
    REPO_ROOT
    / "paper"
    / "Digital Discovery"
    / "ibmdp-rsc-submission-pathA"
    / "figs"
    / "replotted.pdf"
)

# Native RSC single-column width (245.9 pt = 3.415 in), tall column height
FIG_W = 3.42
FIG_H = 6.80
XMAX = 5200.0
XMIN = -200.0
YMIN, YMAX = -0.09, 1.09

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["DejaVu Serif", "Times New Roman", "CMU Serif"],
    "mathtext.fontset": "cm",
    "axes.edgecolor": "#222222",
    "axes.linewidth": 0.65,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.major.size": 2.6,
    "ytick.major.size": 2.6,
    "xtick.major.width": 0.55,
    "ytick.major.width": 0.55,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

# One-to-one mapping: (display_num, quadrant, k_puu_str, csv_filename)
PANELS = [
    (1, "Q1", "0.541", "fig2_panel3_ensemble_tau0.9.csv"),
    (2, "Q2", "0.534", "fig2_panel2_ensemble_tau0.9.csv"),
    (3, "Q3", "0.640", "fig2_panel4_ensemble_tau0.9.csv"),
    (4, "Q4", "0.529", "fig2_panel1_ensemble_tau0.9.csv"),
]


def parse_actions(raw):
    s = (raw or "").strip()
    if not s:
        return ()
    return tuple(json.loads(s))


def load_panel(filename):
    path = DATA_DIR / filename
    rows = []
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            rows.append({
                "eps": float(r["Threshold"]),
                "actions": parse_actions(r["Action_Set"]),
                "util": float(r["Average_Utility"]),
                "freq": int(r["Frequency"]),
            })
    min_eps = min(r["eps"] for r in rows)
    ne = sum(r["freq"] for r in rows if r["eps"] == min_eps)
    for r in rows:
        r["share"] = r["freq"] / ne
    by_eps = {}
    for r in rows:
        by_eps.setdefault(r["eps"], []).append(r)
    mlasp = [max(by_eps[eps], key=lambda x: x["freq"]) for eps in sorted(by_eps)]
    return rows, mlasp, ne


def main():
    cmap = plt.get_cmap("Blues")
    norm = mcolors.Normalize(vmin=0.0, vmax=1.0)

    fig = plt.figure(figsize=(FIG_W, FIG_H), facecolor="white")

    left = 0.148
    right = 0.968
    ax_w = right - left

    # Top strip: compact legend + horizontal colorbar
    leg_ax = fig.add_axes([0.04, 0.952, 0.92, 0.038])
    leg_ax.axis("off")
    handles = [
        Line2D([0], [0], color="#d62728", linestyle="-.", linewidth=1.3, label="MLASP (plurality)"),
        Line2D([0], [0], color="#d62728", marker=">", linestyle="none", markersize=4.8, label="Beyond range"),
        Line2D([0], [0], marker="o", linestyle="none", markersize=4.0,
               markerfacecolor="#c6dbef", markeredgecolor="#444444", markeredgewidth=0.45,
               label="Other batches"),
    ]
    leg_ax.legend(handles=handles, loc="center", ncol=3, frameon=False,
                  fontsize=6.6, handletextpad=0.35, columnspacing=0.9, handlelength=1.7)

    cax = fig.add_axes([left + 0.04, 0.922, ax_w - 0.08, 0.013])
    sm = cm.ScalarMappable(cmap=cmap, norm=norm)
    sm.set_array([])
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal")
    cb.set_ticks([0.0, 0.25, 0.5, 0.75, 1.0])
    cb.set_ticklabels(["0.0", "0.25", "0.5", "0.75", "1.0"])
    cb.ax.tick_params(labelsize=6.5, length=2.0, pad=1.5, width=0.5)
    cb.outline.set_linewidth(0.55)
    cb.set_label("Ensemble vote share", fontsize=6.7, labelpad=2.0)
    cax.xaxis.set_label_position("top")
    cax.xaxis.set_ticks_position("bottom")

    # 4 taller stacked panels with y-ticks every 0.2
    panel_h = 0.166
    gap = 0.034
    top_panel_y = 0.875 - panel_h

    panel_axes = []
    for idx, (comp_num, quad, kpuu_str, fname) in enumerate(PANELS):
        y0 = top_panel_y - idx * (panel_h + gap)
        ax = fig.add_axes([left, y0, ax_w, panel_h])
        panel_axes.append(ax)
        rows, mlasp, _ = load_panel(fname)

        ax.set_xlim(XMIN, XMAX)
        ax.set_ylim(YMIN, YMAX)
        ax.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
        ax.set_yticklabels(["0.0", "0.2", "0.4", "0.6", "0.8", "1.0"], fontsize=6.6)
        ax.set_xticks([0, 1000, 2000, 3000, 4000, 5000])
        if idx == 3:
            ax.set_xticklabels(["0", "1000", "2000", "3000", "4000", "5000"], fontsize=6.6)
            ax.set_xlabel("Ensemble mean planner objective", fontsize=7.6, labelpad=3.0)
        else:
            ax.set_xticklabels([])
        ax.tick_params(top=True, right=True, pad=2.0)
        ax.grid(True, linestyle="--", linewidth=0.4, color="#d5d5d5", zorder=0)

        ax.set_title(
            rf"Compound {comp_num} ({quad}, $k_{{\mathrm{{puu}}}}={kpuu_str}$)",
            fontsize=7.8, pad=3.2, fontweight="medium",
        )

        in_pts = [r for r in rows if r["util"] <= XMAX]
        nbeyond = len(rows) - len(in_pts)
        xs = [r["util"] for r in in_pts]
        ys = [r["eps"] for r in in_pts]
        cs = [r["share"] for r in in_pts]

        mx = [min(m["util"], XMAX * 0.965) for m in mlasp]
        my = [m["eps"] for m in mlasp]
        ax.plot(mx, my, linestyle="-.", color="#d62728", linewidth=1.35, zorder=2)

        ax.scatter(xs, ys, c=cs, cmap=cmap, norm=norm, s=17,
                   edgecolors="#444444", linewidths=0.42, zorder=3)

        off_mlasp = [m for m in mlasp if m["util"] > XMAX]
        if off_mlasp:
            ax.scatter([XMAX * 0.965 for _ in off_mlasp],
                       [m["eps"] for m in off_mlasp],
                       marker=">", s=32, color="#d62728", zorder=4, linewidths=0)

        ann_kw = dict(fontsize=6.6, color="#1a1a1a", va="center")
        line_kw = dict(arrowprops=dict(arrowstyle="-", color="#444444", lw=0.55, shrinkA=1, shrinkB=2.5))

        if comp_num == 1:
            # Q1 (formerly Compound 3): full multi-step cascade + off-range k/P1 at eps=0
            ax.text(0.975, 0.935, f"{nbeyond} of {len(rows)} beyond range\n(max {max(r['util'] for r in rows):,.0f})",
                    transform=ax.transAxes, fontsize=6.5, color="#444444",
                    ha="right", va="top",
                    bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#bbbbbb", lw=0.5))
            ax.annotate(r"$\epsilon=0.0$: $P_1\,k = 36{,}378$",
                        xy=(XMAX * 0.945, 0.0), xytext=(160, 0.075),
                        fontsize=6.5, color="#b81d1f", ha="left", va="center",
                        bbox=dict(boxstyle="round,pad=0.20", facecolor="#fff5f5", edgecolor="#d98880", lw=0.55),
                        arrowprops=dict(arrowstyle="->", color="#d62728", lw=0.8,
                                        connectionstyle="arc3,rad=0.07", shrinkA=2, shrinkB=2))
            bx = 1440
            ax.plot([bx - 80, bx, bx, bx - 80], [0.5, 0.5, 1.0, 1.0], color="#444444", lw=0.55)
            ax.text(bx + 100, 0.75, r"$P_2$ ($\epsilon=0.5$–$1.0$)",
                    fontsize=6.5, color="#1a1a1a", va="center", ha="left")
            ax.annotate(r"$P_1\,P_2\,B_1$", xy=(1214.3, 0.4), xytext=(2200, 0.55),
                        ha="left", **ann_kw, **line_kw)
            ax.annotate(r"$P_1\,B_1$", xy=(3041.1, 0.3), xytext=(3850, 0.48),
                        ha="center", **ann_kw, **line_kw)
            ax.annotate(r"$k$", xy=(4000.0, 0.18), xytext=(4580, 0.25),
                        ha="left", **ann_kw, **line_kw)

        elif comp_num == 2:
            # Q2: B1 for eps=0.1-1.0, k at eps=0.0
            bx = 1430
            ax.plot([bx - 80, bx, bx, bx - 80], [0.1, 0.1, 1.0, 1.0], color="#444444", lw=0.55)
            ax.text(bx + 110, 0.55, r"$B_1$ ($\epsilon=0.1$–$1.0$)",
                    fontsize=6.6, color="#1a1a1a", va="center", ha="left")
            ax.annotate(r"$k$", xy=(4049.1, 0.0), xytext=(3720, 0.30), ha="center", **ann_kw, **line_kw)

        elif comp_num == 3:
            # Q3 (formerly Compound 4): prior satisfies eps >= 0.17 (no assay needed)
            ax.text(2850, 0.62, "Prior already satisfies\n$\\epsilon\\geq 0.17$ (no assay needed)",
                    fontsize=6.6, color="#666666", ha="center", va="center", style="italic")
            ax.annotate(r"$\emptyset$ ($\epsilon=0.17$)", xy=(0.0, 0.1684), xytext=(620, 0.42),
                        ha="left", **ann_kw, **line_kw)
            ax.annotate(r"$P_2$", xy=(400.0, 0.1), xytext=(1100, 0.23), ha="left", **ann_kw, **line_kw)
            ax.annotate(r"$k$", xy=(4000.0, 0.0), xytext=(3700, 0.30), ha="center", **ann_kw, **line_kw)

        elif comp_num == 4:
            # Q4 (formerly Compound 1): no Pareto points retained above eps=0.2
            ax.text(2600, 0.62, "No Pareto points retained\nabove $\\epsilon=0.2$",
                    fontsize=6.6, color="#666666", ha="center", va="center", style="italic")
            ax.annotate(r"$k$", xy=(4000.5, 0.0), xytext=(3620, 0.30), ha="center", **ann_kw, **line_kw)
            ax.annotate(r"$B_1$", xy=(400.0, 0.2), xytext=(1050, 0.42), ha="left", **ann_kw, **line_kw)
            ax.annotate(r"$P_2$", xy=(400.0, 0.1), xytext=(1050, 0.16), ha="left", **ann_kw, **line_kw)

    mid_y = (panel_axes[0].get_position().y1 + panel_axes[3].get_position().y0) / 2
    fig.text(0.032, mid_y, r"Terminal uncertainty tolerance $\epsilon$",
             rotation=90, ha="center", va="center", fontsize=7.8)

    key_text = (
        r"Codes:  $k$ = $\mathit{in\ vivo}$ $k_{\mathrm{puu}}$ (\$4,000),  "
        r"$P_1$ = 100 nM PgP (\$400)" + "\n" +
        r"$P_2$ = 1 $\mu$M PgP (\$400),  $B_1$ = 100 nM BCRP (\$400),  "
        r"$\emptyset$ = no assay (\$0)"
    )
    fig.text(0.50, 0.028, key_text, ha="center", va="center", fontsize=6.5, color="#222222",
             linespacing=1.35,
             bbox=dict(boxstyle="round,pad=0.35", facecolor="#f7f7f7", edgecolor="#cccccc", lw=0.6))

    fig.savefig(OUT_PDF, format="pdf")
    print(f"Wrote {OUT_PDF}")


if __name__ == "__main__":
    main()
