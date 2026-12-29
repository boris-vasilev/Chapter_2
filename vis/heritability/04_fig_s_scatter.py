#!/usr/bin/env python
"""Supplementary scatter, one point per fitted gene set: signed enrichment z
against tau* z (supp/heritability/enrichment_vs_tau.pdf).

Dashed lines at the FDR 5% thresholds of the expanded-set family (regulators
+ targets): the largest p with BH q < 0.05, or the rank-1 BH hurdle 0.05 / m
when no set passes. Enrichment is two-sided (lines at +/- z); tau* is
one-sided (H1: tau* > 0), so its line is at +z only. Dotted: nominal
p = 0.05. Anchors have their own BH family (not drawn). Colour = annotation,
shape = IMD / control.
"""

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import norm, t as tdist

from hcommon import FDR, FITTED, H_ANNOT_LABEL, H_ANNOTS, load_long
from common import ANNOT_COLORS, GROUP_SHORT, GROUPS, SUPP, axes_in, print_style, save

MARKER = {"IMD": "o", "non-IMD": "^"}
W, H = 4.45, 3.0


def legend_handles():
    hs = [Line2D([], [], ls="", marker="o", markersize=4, color=ANNOT_COLORS[a],
                 label=H_ANNOT_LABEL[a]) for a in H_ANNOTS]
    hs += [Line2D([], [], ls="", marker=MARKER[g], markersize=4, color="#52514e",
                  markerfacecolor="none", mew=0.7, label=GROUP_SHORT[g]) for g in GROUPS]
    return hs


def points(ax, df, x, y):
    for a in H_ANNOTS:
        for g in GROUPS:
            d = df[(df.annot == a) & (df.group == g)]
            ax.scatter(d[x], d[y], s=11, marker=MARKER[g], color=ANNOT_COLORS[a],
                       alpha=0.85, lw=0, zorder=3)


def fdr_p(fam, p_col, q_col):
    """p threshold for BH FDR 5% within one family."""
    sig = fam.loc[fam[q_col] < FDR, p_col]
    return sig.max() if len(sig) else FDR / fam[p_col].notna().sum()


def tau_figure(fit):
    fig = plt.figure(figsize=(W, H))
    ax = axes_in(fig, 0.5, 0.42, 2.45, 2.45)
    # Enrichment z comes from ldsc's two-sided t test (200 jackknife blocks);
    # tau* z is normal and tested one-sided.
    exp = fit[fit.fdr_family == "expanded"]
    ze = tdist(200).isf(fdr_p(exp, "enrichment_p", "enrichment_fdr") / 2)
    zt = norm.isf(fdr_p(exp, "tau_star_p", "tau_star_fdr"))
    for z, ls in [(1.96, ":"), (ze, "--")]:
        for s in (-1, 1):
            ax.axvline(s * z, color="#8a8985", lw=0.5, ls=ls, zorder=1)
    for z, ls in [(norm.isf(0.05), ":"), (zt, "--")]:
        ax.axhline(z, color="#8a8985", lw=0.5, ls=ls, zorder=1)
    points(ax, fit, "enrichment_z", "tau_star_z")
    ax.set_xlabel("Enrichment z")
    ax.set_ylabel("τ* z")
    hs = legend_handles() + [
        Line2D([], [], color="#8a8985", lw=0.6, ls="--", label=f"FDR {FDR} (expanded)"),
        Line2D([], [], color="#8a8985", lw=0.6, ls=":", label="p = 0.05")]
    fig.legend(handles=hs, loc="upper left", bbox_to_anchor=(3.05 / W, 2.87 / H),
               borderaxespad=0, handletextpad=0.3)
    return fig, ze, zt


def main():
    fit = load_long().query("status == @FITTED")
    with print_style():
        fig, ze, zt = tau_figure(fit)
        save(fig, SUPP / "heritability" / "enrichment_vs_tau", exact=True)
    print(f"FDR thresholds: |enrichment z| >= {ze:.2f}, |tau* z| >= {zt:.2f}")


if __name__ == "__main__":
    main()
