#!/usr/bin/env python
"""Jaccard overlap of gene sets between diseases.

  main/regulator_overlap.pdf  regulator sets at Rest, 8 h and 48 h, and below
                              them the matched-random-anchor null
  supp/target_overlap.pdf     target sets at Rest, 8 h and 48 h
  data/jaccard_{regulators|targets}_<cond>_observed.csv, the matrices
  data/jaccard_regulators_matched_null.csv, the null panel

Ordering: average-linkage clustering on 1 - mean observed Jaccard across the
three conditions, shared by the three heatmaps of a figure. Axis labels are
disease names coloured by IMD / non-IMD, with a class strip on both axes.

The anchor heatmap of Fig. 2.1C is drawn by 07_fig_2_1.py with
draw_anchor_jaccard_print().

Matched-random-anchor null (regulators; as poster panel D2): each trait has
200 property-matched pseudo-anchor draws expanded to regulator sets
(PSEUDO_DIR/<study>/perm<k>/, written by hub_exclusion/01_pseudo_sets.py).
For each pair class (IMD-IMD, IMD-control, control-control; same-GWAS pairs
excluded) and condition, the observed value is the median Jaccard over
pairs; per draw k the same median is taken pairing trait a's draw k with
trait b's draw k+1 (200 wraps to 1), so the two traits use independent
random streams (draw k uses seed 42 + k for every trait). The null is the
median and 2.5-97.5% quantiles of those 200 per-draw medians.
"""

import itertools

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.spatial.distance import squareform

from common import (ANNOT_LABEL, COND_LABEL, COND_SHORT, CONDS, GROUP_COLORS, GROUP_LABEL,
                    GROUP_SHORT, GROUPS, MAIN, PSEUDO_DIR, SUPP, color_ticklabels,
                    load_diseases, load_gene_sets, name, read_gene_set, save, write_csv)

CMAP = "Blues"
MASKED = "#f1f1ef"         # masked diagonal in print heatmaps
OUTLINE = "#0b0b0b"
UNDEFINED = "#d6d5d0"
LABEL_PT = 8
CELL_IN = 0.30          # heatmap cell size in inches
LABEL_IN = 2.0          # room for the longest disease name at LABEL_PT
OUTPUT = {"regulators_H4": MAIN / "regulator_overlap", "targets_H4": SUPP / "target_overlap"}

# Matched-random-anchor null (regulator figure, lower panel)
PAIR_CLASSES = ["IMD–IMD", "IMD–control", "control–control"]
CLASS_STYLE = {
    "IMD–IMD": dict(color=GROUP_COLORS["IMD"]),
    "IMD–control": dict(color=GROUP_COLORS["IMD"], fillstyle="left",
                        markerfacecoloralt=GROUP_COLORS["non-IMD"]),
    "control–control": dict(color=GROUP_COLORS["non-IMD"]),
}
NULL_BAND = "#dcdbd6"
NULL_LINE = "#52514e"
NULL_IN = 3.0           # height of the null panel (inches)


def jaccard_matrix(sets):
    n = len(sets)
    m = np.eye(n)
    for i, j in itertools.combinations(range(n), 2):
        union = len(sets[i] | sets[j])
        m[i, j] = m[j, i] = len(sets[i] & sets[j]) / union if union else 0.0
    return m


def cluster_order(m):
    d = 1 - m
    np.fill_diagonal(d, 0)
    return leaves_list(linkage(squareform(d, checks=False), "average",
                               optimal_ordering=True))


def offdiag(m):
    return m[~np.eye(len(m), dtype=bool)]


def draw(ax, m, studies, diseases, title, vmin, vmax, cmap, show_ylabels=True):
    n = len(studies)
    cm = plt.get_cmap(cmap).copy()
    cm.set_bad(UNDEFINED)
    shown = m.copy()
    np.fill_diagonal(shown, 1.0)
    im = ax.imshow(np.ma.masked_invalid(shown), cmap=cm, vmin=vmin, vmax=vmax,
                   interpolation="nearest")
    names = [name(diseases, s) for s in studies]
    ax.set_xticks(range(n))
    ax.set_xticklabels(names, rotation=90, fontsize=LABEL_PT)
    color_ticklabels(ax.get_xticklabels(), studies, diseases)
    ax.set_yticks(range(n))
    if show_ylabels:
        ax.set_yticklabels(names, fontsize=LABEL_PT)
        color_ticklabels(ax.get_yticklabels(), studies, diseases)
    else:
        ax.set_yticklabels([])
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)

    # IMD / non-IMD strip along the top and left edges.
    codes = np.array([[GROUPS.index(diseases.loc[s, "group"]) for s in studies]])
    strip = ListedColormap([GROUP_COLORS[g] for g in GROUPS])
    ax.imshow(codes, cmap=strip, vmin=0, vmax=len(GROUPS) - 1, aspect="auto",
              extent=(-0.5, n - 0.5, -0.9, -0.6))
    ax.imshow(codes.T, cmap=strip, vmin=0, vmax=len(GROUPS) - 1, aspect="auto",
              extent=(-0.9, -0.6, n - 0.5, -0.5))
    ax.set_xlim(-0.95, n - 0.5)
    ax.set_ylim(n - 0.5, -0.95)

    ax.set_title(title, loc="left", fontsize=11)
    return im


def group_handles(short=False):
    labels = GROUP_SHORT if short else GROUP_LABEL
    return [Patch(color=GROUP_COLORS[g], label=labels[g]) for g in GROUPS]


def legend(fig, axes):
    """Group legend just above the heatmaps (not the figure top)."""
    handles = group_handles()
    top = max(ax.get_position().y1 for ax in axes)
    fig.legend(handles=handles, loc="lower center", ncol=len(handles),
               bbox_to_anchor=(0.5, top + 0.06))


def write_matrix(m, studies, diseases, filename):
    lab = [name(diseases, s) for s in studies]
    write_csv(pd.DataFrame(m, index=lab, columns=lab).reset_index(names=""), filename,
              float_format="%.5g")


def anchor_jaccard(sets, studies):
    """(matrix, clustering order) for the condition-independent anchor sets."""
    m = jaccard_matrix([sets[(s, "Rest", "H4_genes")] for s in studies])
    return m, cluster_order(m)


def pair_class(diseases, a, b):
    """IMD–IMD / IMD–control / control–control; None for same-GWAS pairs."""
    ga, gb = diseases.loc[a, "sample_group"], diseases.loc[b, "sample_group"]
    if isinstance(ga, str) and ga == gb:
        return None
    g = tuple(sorted(str(diseases.loc[s, "group"]) for s in (a, b)))
    return {("IMD", "IMD"): "IMD–IMD", ("IMD", "non-IMD"): "IMD–control",
            ("non-IMD", "non-IMD"): "control–control"}[g]


def _jaccard(a, b):
    u = len(a | b)
    return len(a & b) / u if u else np.nan


def matched_null(sets, studies, diseases, annot="regulators_H4"):
    """Observed vs matched-random-anchor median Jaccard per pair class and condition.

    See the module docstring.
    """
    if not PSEUDO_DIR.is_dir():
        raise SystemExit(f"No pseudo-anchor sets at {PSEUDO_DIR}: run "
                         "hub_exclusion/01_pseudo_sets.py")
    draws = sorted(int(p.name[4:]) for p in (PSEUDO_DIR / studies[0]).glob("perm*"))
    n = len(draws)
    assert draws == list(range(1, n + 1)), f"perm folders not 1..{n} in {PSEUDO_DIR}"
    pairs = [(a, b, k) for a, b in itertools.combinations(studies, 2)
             if (k := pair_class(diseases, a, b))]
    rows = []
    for c in CONDS:
        pseudo = {(s, k): frozenset(read_gene_set(
                      PSEUDO_DIR / s / f"perm{k}" / "gene_sets" / f"{s}_{c}_{annot}.txt"))
                  for s in studies for k in draws}
        for cls in PAIR_CLASSES:
            pp = [(a, b) for a, b, k in pairs if k == cls]
            # observed: empty union counts as 0 (jaccard_matrix); null: skipped
            obs = np.median([jaccard_matrix([sets[(a, c, annot)], sets[(b, c, annot)]])[0, 1]
                             for a, b in pp])
            per_draw = np.array([np.nanmedian([_jaccard(pseudo[(a, k)], pseudo[(b, k % n + 1)])
                                               for a, b in pp]) for k in draws])
            rows.append(dict(annot=annot, condition=c, pair_class=cls, n_pairs=len(pp),
                             n_draws=n, observed_median=obs,
                             null_median=np.median(per_draw),
                             null_q025=np.quantile(per_draw, 0.025),
                             null_q975=np.quantile(per_draw, 0.975),
                             frac_draws_ge_observed=(per_draw >= obs).mean()))
    return pd.DataFrame(rows)


def draw_null(ax, null):
    """Observed median Jaccard (points) against the matched-anchor null (grey)."""
    t = null.set_index(["pair_class", "condition"])
    xs, labels = [], []
    for i, cls in enumerate(PAIR_CLASSES):
        for j, c in enumerate(CONDS):
            x, r = i * 3.6 + j, t.loc[(cls, c)]
            ax.bar(x, r.null_q975 - r.null_q025, bottom=r.null_q025, width=0.5,
                   color=NULL_BAND, lw=0, zorder=1)
            ax.plot([x - 0.25, x + 0.25], [r.null_median] * 2, color=NULL_LINE, lw=1.5,
                    zorder=2)
            ax.plot(x, r.observed_median, ls="", marker="o", ms=9, mec=OUTLINE, mew=0.6,
                    zorder=3, **CLASS_STYLE[cls])
            xs.append(x)
            labels.append(COND_SHORT[c])
        n_pairs = int(t.loc[cls].n_pairs.iloc[0])
        ax.text(i * 3.6 + 1, -0.16, f"{cls}\n{n_pairs} pairs", ha="center", va="top",
                transform=ax.get_xaxis_transform(), linespacing=1.3)
    ax.set_xticks(xs, labels)
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.7, 2 * 3.6 + 2.7)
    ax.set_ylim(0, 1.15 * max(null.null_q975.max(), null.observed_median.max()))
    ax.grid(axis="y")
    ax.set_axisbelow(True)
    ax.set_ylabel("Median Jaccard\nover trait pairs")
    n_draws = int(null.n_draws.iloc[0])
    handles = [Line2D([], [], ls="", marker="o", ms=9, mec=OUTLINE, mew=0.6,
                      color=GROUP_COLORS["IMD"], label="Observed"),
               Patch(color=NULL_BAND, label=f"Matched random anchors: 2.5–97.5% of {n_draws} draws"),
               Line2D([], [], color=NULL_LINE, lw=1.5, label="Matched random anchors: median")]
    ax.legend(handles=handles, loc="upper right")
    ax.set_title(f"{ANNOT_LABEL['regulators_H4']} – observed vs matched random anchors",
                 loc="left", fontsize=11)


def draw_print(ax, m, studies, diseases, vmin, vmax, cmap):
    """Print-size heatmap: rows 'Name  k', columns numbered k, diagonal masked.
    Values outside [vmin, vmax] are clipped to the colour range."""
    n = len(studies)
    cm = plt.get_cmap(cmap).copy()
    cm.set_bad(MASKED)
    shown = m.astype(float).copy()
    np.fill_diagonal(shown, np.nan)
    im = ax.imshow(np.ma.masked_invalid(shown), cmap=cm, vmin=vmin, vmax=vmax,
                   interpolation="nearest", aspect="auto")
    ax.set_xticks(range(n))
    # Numbers at the tick size; rotated so two digits fit a narrow cell.
    ax.set_xticklabels([str(k + 1) for k in range(n)], rotation=90)
    ax.set_yticks(range(n))
    ax.set_yticklabels([f"{name(diseases, s)}  {k + 1}" for k, s in enumerate(studies)])
    color_ticklabels(ax.get_yticklabels(), studies, diseases)
    color_ticklabels(ax.get_xticklabels(), studies, diseases)
    ax.tick_params(length=0, pad=1.5)
    for sp in ax.spines.values():
        sp.set_visible(False)
    codes = np.array([[GROUPS.index(diseases.loc[s, "group"]) for s in studies]])
    strip = ListedColormap([GROUP_COLORS[g] for g in GROUPS])
    ax.imshow(codes, cmap=strip, vmin=0, vmax=len(GROUPS) - 1, aspect="auto",
              extent=(-0.5, n - 0.5, -0.85, -0.6))
    ax.imshow(codes.T, cmap=strip, vmin=0, vmax=len(GROUPS) - 1, aspect="auto",
              extent=(-0.85, -0.6, n - 0.5, -0.5))
    ax.set_xlim(-0.9, n - 0.5)
    ax.set_ylim(n - 0.5, -0.9)
    return im


def draw_anchor_jaccard_print(ax, cax, sets, diseases):
    """Anchor Jaccard heatmap for Fig. 2.1C, with a colour bar in ``cax``."""
    studies = [s for s in diseases.index if (s, "Rest", "H4_genes") in sets]
    m, o = anchor_jaccard(sets, studies)
    im = draw_print(ax, m[np.ix_(o, o)], [studies[i] for i in o], diseases,
                    0, max(offdiag(m).max(), 0.05), CMAP)
    cb = ax.figure.colorbar(im, cax=cax)
    cb.set_label("Jaccard index")
    cb.outline.set_linewidth(0.5)
    return im


def overlap_figure(obs, order, studies, diseases, annot, null=None):
    """Three heatmaps (Rest, 8 h, 48 h) and, if given, the null panel below."""
    side = CELL_IN * len(studies)
    w, h = LABEL_IN + 3 * (side + 0.25) + 1.2, side + LABEL_IN + 0.8
    # Room below the heatmaps (and their rotated labels) for the null panel;
    # the heatmap area keeps the default 0.11-0.88 of the original height.
    extra = NULL_IN + 1.5 if null is not None else 0.0
    H = h + extra
    fig, axes = plt.subplots(1, len(CONDS), figsize=(w, H),
                             gridspec_kw={"wspace": 0.08, "bottom": (extra + 0.11 * h) / H,
                                          "top": (extra + 0.88 * h) / H})
    vmax = max(offdiag(obs[c]).max() for c in CONDS)
    for k, (ax, c) in enumerate(zip(axes, CONDS)):
        im = draw(ax, obs[c][np.ix_(order, order)], [studies[i] for i in order], diseases,
                  f"{ANNOT_LABEL[annot]} – {COND_LABEL[c]}", 0, vmax, CMAP,
                  show_ylabels=(k == 0))
    fig.colorbar(im, ax=list(axes), shrink=0.6, label="Jaccard index", pad=0.02)
    legend(fig, axes)
    if null is not None:
        # Span the heatmaps; top 0.5 in below the lowest rotated label.
        fig.canvas.draw()
        r = fig.canvas.get_renderer()
        inch = fig.dpi_scale_trans.inverted()
        label_bottom = min(ax.get_tightbbox(r).transformed(inch).y0 for ax in axes)
        x0, x1 = axes[0].get_position().x0, axes[-1].get_position().x1
        top, bottom = label_bottom - 0.5, 0.9
        draw_null(fig.add_axes([x0, bottom / H, x1 - x0, (top - bottom) / H]), null)
    return fig


def main():
    diseases = load_diseases()
    sets = load_gene_sets()
    studies = [s for s in diseases.index if (s, "Rest", "H4_genes") in sets]
    for annot in ["regulators_H4", "targets_H4"]:
        short = annot.split("_")[0]
        obs = {c: jaccard_matrix([sets[(s, c, annot)] for s in studies]) for c in CONDS}
        order = cluster_order(np.mean(list(obs.values()), axis=0))
        for c in CONDS:
            write_matrix(obs[c][np.ix_(order, order)], [studies[i] for i in order],
                         diseases, f"jaccard_{short}_{c}_observed.csv")
        null = None
        if annot == "regulators_H4":
            null = matched_null(sets, studies, diseases)
            write_csv(null, "jaccard_regulators_matched_null.csv", float_format="%.5g")
        save(overlap_figure(obs, order, studies, diseases, annot, null), OUTPUT[annot])


if __name__ == "__main__":
    main()
