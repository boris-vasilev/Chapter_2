#!/usr/bin/env python
"""fig_overlap - regulator-set overlap after removing hub knockdowns.

  1a  Observed regulator-set Jaccard at Stim 8 h after removing 0 / 1 / 5 /
      10 % hubs (hub lists from hubs_0.90-0.95-0.99.csv). Trait order and
      colour scale as 04_jaccard_heatmaps.py (average-linkage clustering of the
      mean observed Jaccard over conditions at 0 %; Blues, shared scale).
      Boxes: related-GWAS pairs. Grey: both sets empty.
  1b  Median Jaccard by pair class vs % removed, per condition (related-GWAS
      pairs excluded). Solid: hub removal; dashed with band: removal of the same
      number of random knockdowns with >= 1 edge (median and 95 % band over
      50 repeats).
  1c  Median regulator-set size, % of remaining knockdowns with an effect.
  2   Fraction of the real regulator set recovered by matched pseudo-anchor
      regulator sets (200 permutations), removal applied before expansion.
      Thin lines: per-trait median over permutations (hub removal); thick:
      median over traits, hub (solid) and random (dashed, 95 % band over
      repeats). AITD and COA highlighted, with their 95 % range over
      permutations (hub removal).
Data: data/ov_1a_pairs.csv, ov_1b_summary.csv, ov_1c_summary.csv,
ov_2_trait.csv, ov_2_group.csv. Writes main/hub_exclusion/overlap.pdf.
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from ov_common import (CONDS, DOUT, HIGHLIGHT, MAIN_COND, MAIN_HX, PAIR_CLASSES, PCTS,
                       anchors, load_diseases, related, regulator_set,
                       studies)
from common import (COND_COLORS, COND_LABEL, COND_SHORT, GROUP_COLORS, GROUP_SHORT,
                    PRINT_W, PT, axes_in, panel_label, print_style, save)
from hxplot import _heatmap, jacc

XP = {p: i for i, p in enumerate(PCTS)}
DODGE = {c: (i - 1) * 0.1 for i, c in enumerate(CONDS)}
HL_COLOR = {"AITD_Saevarsdottir_32581359_1": "#eb6834", "ASTCO_Ferreira_30929738_1": "#1baf7a"}


def pct_axis(ax, label=True):
    ax.set_xticks(range(len(PCTS)))
    ax.set_xticklabels([str(p) for p in PCTS])
    ax.set_xlim(-0.35, len(PCTS) - 0.65)
    if label:
        ax.set_xlabel("% of knockdowns removed")


def deg0_order():
    """04_jaccard_heatmaps.py --order shared, regulators, at 0 % removal."""
    st = studies()
    ms = [jacc.jaccard_matrix([regulator_set(anchors()[s], c) for s in st]) for c in CONDS]
    return [st[i] for i in jacc.cluster_order(np.mean(ms, axis=0))]


def hub_vs_random(ax, x, hub, rmed, rlo, rhi, color, dodge=0.0, lw=0.9):
    xs = np.array([XP[p] for p in x]) + dodge
    ax.fill_between(xs, rlo, rhi, color=color, alpha=0.18, lw=0)
    ax.plot(xs, rmed, color=color, ls="--", lw=lw)
    ax.plot(xs, hub, color=color, ls="-", lw=lw, marker="o", ms=2.2)


def main():
    diseases = load_diseases()
    pairs = pd.read_csv(DOUT / "ov_1a_pairs.csv")
    b = pd.read_csv(DOUT / "ov_1b_summary.csv")
    c1 = pd.read_csv(DOUT / "ov_1c_summary.csv")
    t2 = pd.read_csv(DOUT / "ov_2_trait.csv")
    g2 = pd.read_csv(DOUT / "ov_2_group.csv")
    order = deg0_order()
    pos = {s: i for i, s in enumerate(order)}
    outline = [(pos[a], pos[b_]) for a in order for b_ in order if a != b_ and related(a, b_)]

    with print_style():
        W, H = PRINT_W, 7.55
        fig = plt.figure(figsize=(W, H))
        # 1a
        panel_label(fig, 0.02, H - 0.05, "a", "Regulator-set Jaccard, Stim 8 h, hubs removed")
        side, gap, x0, y0 = 1.27, 0.07, 0.42, H - 0.5 - 1.27
        sub = pairs[pairs.condition == MAIN_COND]
        vmax = sub.jaccard.max()
        for k, pct in enumerate(PCTS):
            m = np.full((len(order),) * 2, np.nan)
            for r in sub[sub.pct_removed == pct].itertuples():
                m[pos[r.study_a], pos[r.study_b]] = m[pos[r.study_b], pos[r.study_a]] = r.jaccard
            ax = axes_in(fig, x0 + k * (side + gap), y0, side, side)
            im = _heatmap(ax, m, order, diseases, 0, vmax, jacc.CMAP, k == 0, outline)
            ax.set_title(f"{pct} % removed", fontsize=PT["tick"], pad=5)
        cax = axes_in(fig, x0 + 4 * (side + gap), y0 + 0.15 * side, 0.06, 0.7 * side)
        cb = fig.colorbar(im, cax=cax)
        cb.outline.set_linewidth(0.5)
        cb.ax.tick_params(labelsize=PT["tick"] - 1, length=2, width=0.5, pad=1)
        cb.set_label("Jaccard", fontsize=PT["tick"], labelpad=1)
        fig.legend(handles=[Patch(color=GROUP_COLORS[g], label=GROUP_SHORT[g])
                            for g in ["IMD", "non-IMD"]] +
                   [Patch(facecolor="white", edgecolor="#0b0b0b", lw=0.6,
                          label="Related GWAS (same study)"),
                    Patch(color="#dcdbd6", label="Both sets empty")],
                   loc="upper left", ncol=4, bbox_to_anchor=(x0 / W, (y0 - 0.05) / H),
                   handlelength=1.0, columnspacing=1.0)

        # 1b, 1c
        top = y0 - 0.55
        panel_label(fig, 0.02, top, "b", "Median Jaccard by pair class")
        bw, bh, bx = 1.12, 1.05, 0.62
        first = None
        for j, k in enumerate(PAIR_CLASSES):
            ax = axes_in(fig, bx + j * (bw + 0.1), top - 0.52 - bh, bw, bh, sharey=first)
            first = first or ax
            for c in CONDS:
                d = b[(b.pair_class == k) & (b.condition == c)].sort_values("pct_removed")
                hub_vs_random(ax, d.pct_removed, d.hub, d.random_median, d.random_q025,
                              d.random_q975, COND_COLORS[c], DODGE[c])
            ax.set_title(k, fontsize=PT["tick"], pad=3)
            pct_axis(ax, label=(j == 1))
            if j:
                ax.tick_params(axis="y", labelleft=False)
            else:
                ax.set_ylabel("Median Jaccard")
            ax.set_ylim(bottom=0)
        cx = bx + 3 * (bw + 0.1) + 0.55
        panel_label(fig, cx - 0.45, top, "c", "Regulator-set size")
        ax = axes_in(fig, cx, top - 0.52 - bh, 1.25, bh)
        for c in CONDS:
            d = c1[c1.condition == c].sort_values("pct_removed")
            hub_vs_random(ax, d.pct_removed, d.hub, d.random_median, d.random_q025,
                          d.random_q975, COND_COLORS[c], DODGE[c])
        ax.set_ylabel("Median size (% of\nknockdowns with effect)")
        ax.set_ylim(bottom=0)
        pct_axis(ax)
        style = [Line2D([], [], color="#52514e", marker="o", ms=2.5, label="Hubs removed"),
                 Line2D([], [], color="#52514e", ls="--", label="Random removed (95 % band)")]
        fig.legend(handles=[Line2D([], [], color=COND_COLORS[c], lw=1.5, label=COND_SHORT[c])
                            for c in CONDS] + style,
                   loc="upper left", ncol=5, bbox_to_anchor=(bx / W, (top - 0.14) / H),
                   columnspacing=1.0)

        # 2
        top2 = top - 0.52 - bh - 0.6
        panel_label(fig, 0.02, top2, "d",
                    "Real regulator set recovered by pseudo-anchor regulator sets")
        pw, ph, px = 1.6, 0.95, 0.75
        for i, grp in enumerate(["IMD", "control"]):
            first = None
            for j, c in enumerate(CONDS):
                ax = axes_in(fig, px + j * (pw + 0.18), top2 - 0.4 - (i + 1) * ph - i * 0.12,
                             pw, ph, sharey=first)
                first = first or ax
                tt = t2[(t2.group == grp) & (t2.condition == c)]
                for s, d in tt.groupby("study"):
                    d = d.sort_values("pct_removed")
                    xs = [XP[p] for p in d.pct_removed]
                    if s in HL_COLOR:
                        ax.fill_between(xs, d.hub_q025, d.hub_q975, color=HL_COLOR[s],
                                        alpha=0.15, lw=0)
                        ax.plot(xs, d.hub_median, color=HL_COLOR[s], lw=1.0, zorder=4)
                        ax.text(xs[-1] + 0.08, d.hub_median.iloc[-1], d.trait.iloc[0],
                                color=HL_COLOR[s], fontsize=PT["tick"] - 1, va="center")
                    else:
                        ax.plot(xs, d.hub_median, color="#c9c8c3", lw=0.4, zorder=1)
                gg = g2[(g2.group == grp) & (g2.condition == c)].sort_values("pct_removed")
                col = GROUP_COLORS["IMD" if grp == "IMD" else "non-IMD"]
                hub_vs_random(ax, gg.pct_removed, gg.hub, gg.random_median, gg.random_q025,
                              gg.random_q975, col, lw=1.3)
                ax.set_ylim(0, 1)
                pct_axis(ax, label=(i == 1 and j == 1))
                if i == 0:
                    ax.set_title(COND_LABEL[c], fontsize=PT["tick"], pad=3)
                    ax.set_xticklabels([])
                if j:
                    ax.tick_params(axis="y", labelleft=False)
                else:
                    ax.set_ylabel(f"{'IMDs' if grp == 'IMD' else 'Controls'}\nfraction recovered")
        fig.legend(handles=[Line2D([], [], color="#c9c8c3", lw=0.8, label="Trait (hubs removed)"),
                            Line2D([], [], color="#52514e", lw=1.3, marker="o", ms=2.5,
                                   label="Median over traits, hubs"),
                            Line2D([], [], color="#52514e", lw=1.3, ls="--",
                                   label="Median over traits, random (95 % band)")],
                   loc="upper left", ncol=3, bbox_to_anchor=(px / W, (top2 - 0.12) / H),
                   columnspacing=1.0)
        save(fig, MAIN_HX / "overlap", exact=True)


if __name__ == "__main__":
    main()
