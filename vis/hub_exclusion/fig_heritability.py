#!/usr/bin/env python
"""fig_heritability - does regulator-set tau* change with hub exclusion?

All estimates come from joint per-condition fits (anchors + regulators +
targets + baselineLD), so each tau* is conditional on the other two sets in
its run; a regulator's change also reflects its target set changing.

  A. Regulator sets, Stim 8 h: tau* with 95 % CI per trait, one dodged point
     per variant. Filled = FDR < 0.05 (BH within each variant over all
     regulator + target sets, as Fig. 4; one-sided).
  B. Regulator sets, IMD vs control, pooled over conditions, vs % excluded:
     median tau* and the number of FDR-significant sets (enrichment, tau*).
  C. Per trait, regulator-set tau* averaged over conditions at 0 % and 10 %,
     joined by lines; IMDs coloured, controls grey. The mean uses the
     conditions in which the set was fitted at both thresholds (n in
     data/h2c_paired.csv; controls without a fit at 10 % are not drawn).

Grey squares = no estimate (set empty or below the 1,000-SNP threshold).

Reads data/hub_exclusion/heritability_long.csv (04_collect_heritability.py); writes
main/hub_exclusion/heritability.pdf, data/hub_exclusion/h2b_summary.csv (B)
and h2c_paired.csv (C).
"""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from ov_common import DOUT, MAIN_COND, MAIN_HX, PCT, VKEYS, load_diseases  # sets sys.path
from common import (GROUP_COLORS, GROUP_LINESTYLE, GROUP_SHORT, PRINT_W, PT, axes_in,
                    disease_order, panel_label, print_style, save)
from hxplot import XPOS, forest, threshold_axis, variant_handles


def load():
    return pd.read_csv(DOUT / "heritability_long.csv")


def summary_table(h):
    """Regulator sets per % excluded and group, pooled over conditions ("all")
    and per condition: medians over fitted sets and FDR-significant counts."""
    s = h[h.annot == "regulators_H4"]
    rows = []
    for cond in ["all"] + sorted(s.condition.unique()):
        sc = s if cond == "all" else s[s.condition == cond]
        for (v, g), x in sc.groupby(["variant", "group"]):
            f = x[x.status == "fitted"]
            rows.append({"condition": cond, "variant": v, "pct_excluded": PCT[v],
                         "group": g, "n_sets": len(x), "n_fitted": len(f),
                         "median_log2_enrichment": f.log2_enrichment.median(),
                         "median_tau_star": f.tau_star.median(),
                         "n_sig_enrichment": int(f.enrichment_sig.astype(bool).sum()),
                         "n_sig_tau_star": int(f.tau_star_sig.astype(bool).sum())})
    return pd.DataFrame(rows)


def trait_order(h, diseases):
    """Fig. 4 order: IMDs then controls, each by anchor count (descending)."""
    a = h[(h.variant == "deg0") & (h.annot == "H4_genes")].groupby("study").n_genes.max()
    return [s for s in disease_order(diseases, a) if s in a.index]


def xlim_from(ax, vals, pad=0.12):
    v = pd.Series(vals).replace([np.inf, -np.inf], np.nan).dropna()
    lo, hi = min(v.min(), 0), max(v.max(), 0)
    ax.set_xlim(lo - pad * (hi - lo), hi + pad * (hi - lo))


def paired_table(h, diseases):
    """Per trait and threshold: regulator-set tau* averaged over the conditions
    fitted both at 0 % and at that threshold (and the 0 % mean over the same
    conditions)."""
    r = h[(h.annot == "regulators_H4") & (h.status == "fitted")]
    base = r[r.variant == "deg0"][["study", "condition", "tau_star"]]
    rows = []
    for v in VKEYS[1:]:
        m = base.merge(r[r.variant == v][["study", "condition", "tau_star"]],
                       on=["study", "condition"], suffixes=("_deg0", ""))
        for s, g in m.groupby("study"):
            rows.append({"study": s, "disease": diseases.loc[s, "display_name"],
                         "abbrev": diseases.loc[s, "abbrev"],
                         "group": "IMD" if diseases.loc[s, "group"] == "IMD" else "control",
                         "variant": v, "pct_excluded": PCT[v], "n_conditions": len(g),
                         "conditions": ";".join(g.condition),
                         "mean_tau_star_deg0": g.tau_star_deg0.mean(),
                         "mean_tau_star": g.tau_star.mean()})
    return pd.DataFrame(rows)


B_MAIN = [("median_tau_star", "Median τ*"),
          ("n_sig_enrichment", "Sets FDR < 0.05\n(enrichment)"),
          ("n_sig_tau_star", "Sets FDR < 0.05 (τ*)")]


def b_column(fig, x0, top, summ, w=1.55, hgt=0.78, gap=0.2):
    s = summ[summ.condition == "all"]
    for i, (m, ylab) in enumerate(B_MAIN):
        ax = axes_in(fig, x0, top - (i + 1) * hgt - i * gap, w, hgt)
        for g in ["IMD", "non-IMD"]:
            x = s[s.group == g].sort_values("pct_excluded")
            ax.plot([XPOS[v] for v in x.variant], x[m], color=GROUP_COLORS[g],
                    ls=GROUP_LINESTYLE[g], marker="o", ms=2.2, lw=0.8)
        if m.startswith("median"):
            ax.axhline(0, color="#9a9994", lw=0.5, zorder=0)
        else:
            ax.set_ylim(bottom=0)
            ax.yaxis.set_major_locator(plt.MaxNLocator(4, integer=True))
        ax.set_ylabel(ylab, fontsize=PT["tick"])
        threshold_axis(ax, label=(i == len(B_MAIN) - 1))
        if i < len(B_MAIN) - 1:
            ax.set_xticklabels([])


def spread(y, gap):
    """Nudge sorted label positions apart by at least ``gap``."""
    o = np.argsort(y)
    ys = np.array(y, float)[o]
    for k in range(1, len(ys)):
        ys[k] = max(ys[k], ys[k - 1] + gap)
    shift = (np.array(y, float)[o] - ys).mean()
    out = np.empty_like(ys)
    out[o] = ys + shift
    return out


def c_panel(ax, pair):
    p = pair[pair.variant == "hub0.90"]
    for grp, col, z in [("control", "#b5b4af", 1), ("IMD", GROUP_COLORS["IMD"], 2)]:
        for _, r in p[p.group == grp].iterrows():
            ax.plot([0, 1], [r.mean_tau_star_deg0, r.mean_tau_star], color=col, lw=0.7,
                    marker="o", ms=2.5, zorder=z)
    ax.axhline(0, color="#9a9994", lw=0.5, zorder=0)
    lo, hi = ax.get_ylim()
    ly = spread(p.mean_tau_star.values, 0.042 * (hi - lo))
    for (_, r), y in zip(p.iterrows(), ly):
        col = GROUP_COLORS["IMD"] if r.group == "IMD" else "#8a8985"
        ax.plot([1.03, 1.1], [r.mean_tau_star, y], color="#c9c8c3", lw=0.3, clip_on=False)
        ax.text(1.12, y, r.abbrev, fontsize=PT["tick"] - 1.5, va="center", color=col)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["0", "10"])
    ax.set_xlim(-0.2, 1.45)
    ax.set_xlabel("% of regulators excluded")
    ax.set_ylabel("τ*, mean over conditions")


SIG_HANDLES = [
    plt.Line2D([], [], ls="", marker="o", mfc="#52514e", mec="#52514e", ms=3, label="FDR < 0.05"),
    plt.Line2D([], [], ls="", marker="o", mfc="white", mec="#52514e", ms=3, label="n.s."),
    plt.Line2D([], [], ls="", marker="s", color="#dcdbd6", ms=3, label="No estimate")]


def forest_legend(fig, y, W, H, ncol=7):
    fig.legend(handles=variant_handles() + SIG_HANDLES, ncol=ncol, loc="upper left",
               bbox_to_anchor=(0.02, y / H), fontsize=PT["tick"], columnspacing=0.8,
               handletextpad=0.2, title="% of regulators excluded",
               title_fontsize=PT["tick"], alignment="left")


def main():
    diseases = load_diseases()
    h = load()
    order = trait_order(h, diseases)
    h = h[h.annot.isin(["regulators_H4", "targets_H4"])]
    summ = summary_table(h)
    summ.to_csv(DOUT / "h2b_summary.csv", index=False)
    pair = paired_table(h, diseases)
    pair.to_csv(DOUT / "h2c_paired.csv", index=False)

    sub = h[(h.annot == "regulators_H4") & (h.condition == MAIN_COND)]
    with print_style():
        rowh = 0.165
        side = len(order) * rowh
        W, H = PRINT_W, side + 4.0
        fig = plt.figure(figsize=(W, H))
        top = H - 0.45
        panel_label(fig, 0.02, H - 0.05, "A", "Regulator sets, Stim 8 h")
        ax = axes_in(fig, 1.62, top - side, 1.55, side)
        forest(ax, sub, order, "tau_star", "tau_star_se", "tau_star_sig", "τ*", diseases)
        xlim_from(ax, sub.tau_star)

        bx = 4.35
        panel_label(fig, bx - 0.75, H - 0.05, "B", "IMD vs control, pooled over conditions")
        fig.legend(handles=[plt.Line2D([], [], color=GROUP_COLORS[g], ls=GROUP_LINESTYLE[g],
                                       label=GROUP_SHORT[g]) for g in ["IMD", "non-IMD"]],
                   loc="upper left", ncol=2, columnspacing=1.0,
                   bbox_to_anchor=((bx - 0.75) / W, (H - 0.22) / H))
        b_column(fig, bx, top - 0.05, summ, w=1.75, hgt=(side - 0.45) / 3)
        forest_legend(fig, top - side - 0.4, W, H)

        ctop = top - side - 0.95
        panel_label(fig, 0.02, ctop, "C", "Per-trait τ*, regulator sets")
        ax = axes_in(fig, 0.62, ctop - 0.35 - 1.8, 1.9, 1.8)
        c_panel(ax, pair)
        fig.legend(handles=[plt.Line2D([], [], color=GROUP_COLORS["IMD"], marker="o", ms=2.5,
                                       label="IMD"),
                            plt.Line2D([], [], color="#b5b4af", marker="o", ms=2.5,
                                       label="Control")],
                   loc="upper left", bbox_to_anchor=(3.05 / W, (ctop - 0.35) / H))
        save(fig, MAIN_HX / "heritability", exact=True)


if __name__ == "__main__":
    main()
