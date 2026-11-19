"""Panel D2 - do traits share more regulators than their matched random anchors do?

For each pair of traits and condition: observed Jaccard index between the two
traits' regulator sets (all knockdowns kept), against the Jaccard between
regulator sets expanded from property-matched pseudo-anchors. Pairing: trait
i's draw k with trait j's draw k+1 (k = 1..200, wrapping), so the two draws
use independent random streams (draw k uses seed 42 + k for every trait).
Per draw, the median over pairs is taken; grey = median and 2.5-97.5% of
those 200 per-draw medians. Coloured point = observed median over pairs.

Input: out/checks/pseudo_jaccard_summary.csv (checks/pseudo_jaccard.py, from
results/pseudo_anchor_sets/<deg0>/ and figures/hub_exclusion/data/ov_1a_pairs.csv).
Verified here: observed medians equal ov_1a_pairs.csv, and the summary for
IMD-IMD at Rest is recomputed draw by draw from the pseudo-anchor gene sets.
"""

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

import poster_style as ps
from checks import pseudo_jaccard as pj

SUMMARY = ps.OUT / "checks" / "pseudo_jaccard_summary.csv"
SCHEME = "draw k vs k+1"
CLASSES = ["IMD–IMD", "IMD–control", "control–control"]
STYLE = {"IMD–IMD": dict(color=ps.IMD, mfc=ps.IMD),
         "IMD–control": dict(color=ps.IMD, mfc=ps.IMD, fillstyle="left", markerfacecoloralt=ps.CONTROL),
         "control–control": dict(color=ps.CONTROL, mfc=ps.CONTROL)}


def verify(s):
    """Observed medians from ov_1a; IMD-IMD Rest per-draw medians from the pseudo-anchor gene sets."""
    obs = pd.read_csv(ps.HX / "ov_1a_pairs.csv").query("pct_removed == 0 and pair_class in @CLASSES")
    o = obs.groupby(["pair_class", "condition"]).jaccard.agg(["median", "size"])
    for r in s.itertuples():
        assert np.isclose(o.loc[(r.pair_class, r.condition), "median"], r.observed_median)
        assert o.loc[(r.pair_class, r.condition), "size"] == r.n_pairs
    pairs = obs[(obs.pair_class == "IMD–IMD") & (obs.condition == "Rest")]
    f = lambda st, k: pj.read(pj.PSEUDO / st / f"perm{k}" / "gene_sets" / f"{st}_Rest_regulators_H4.txt")
    studies = set(pairs.study_a) | set(pairs.study_b)
    sets = {(st, k): f(st, k) for st in studies for k in range(1, pj.N + 1)}
    per_draw = pd.Series([np.median([pj.jaccard(sets[(a, k)], sets[(b, k % pj.N + 1)])
                                     for a, b in zip(pairs.study_a, pairs.study_b)]) for k in range(1, pj.N + 1)])
    ref = s.set_index(["pair_class", "condition"]).loc[("IMD–IMD", "Rest")]
    assert np.isclose(per_draw.median(), ref.pseudo_median)
    assert np.isclose(per_draw.quantile(0.025), ref.pseudo_q025)
    assert np.isclose(per_draw.quantile(0.975), ref.pseudo_q975)
    assert np.isclose((per_draw >= ref.observed_median).mean(), ref.frac_draws_ge_observed)


def main():
    num = ps.Numbers("D2")
    s = pd.read_csv(SUMMARY).query("scheme == @SCHEME").copy()
    verify(s)
    src = ps.rel(SUMMARY)
    s = s.set_index(["pair_class", "condition"])
    num.add("draws per trait x condition", pj.N, "poster/figures/checks/pseudo_jaccard.py", "N",
            "pseudo-anchor perm1..perm200")
    num.add("draw pairing", "trait i draw k vs trait j draw k+1 (200 wraps to 1)",
            "poster/figures/checks/pseudo_jaccard.py", "scheme", "independent random streams for the two traits")
    npairs = {k: int(s.n_pairs.xs(k).iloc[0]) for k in CLASSES}
    for k in CLASSES:
        num.add(f"pairs, {k}", npairs[k], src, "n_pairs", "same in every condition; same-study pairs excluded")
    inside = 0
    for k in CLASSES:
        g = s.xs(k)
        num.add(f"{k}: observed median Jaccard (Rest / 8 h / 48 h)",
                " / ".join(f"{g.observed_median[c]:.2f}" for c in ps.CONDS), src, "observed_median",
                "median over pairs")
        num.add(f"{k}: matched random anchors, median [2.5–97.5% of draws] (Rest | 8 h | 48 h)",
                " | ".join(f"{g.pseudo_median[c]:.2f} [{g.pseudo_q025[c]:.2f}–{g.pseudo_q975[c]:.2f}]"
                           for c in ps.CONDS), src, "pseudo_median, pseudo_q025, pseudo_q975",
                "over the 200 per-draw medians over pairs")
        num.add(f"{k}: share of draws reaching the observed median (Rest / 8 h / 48 h)",
                " / ".join(f"{g.frac_draws_ge_observed[c]:.3f}" for c in ps.CONDS), src,
                "frac_draws_ge_observed", "per-draw median ≥ observed median")
        if k != "IMD–IMD":
            inside += ((g.observed_median >= g.pseudo_q025) & (g.observed_median <= g.pseudo_q975)).sum()
    num.add("class x condition cells involving a control trait with the observed median inside the draws' "
            "2.5–97.5% range", f"{inside} of 6", src, "observed_median, pseudo_q025, pseudo_q975",
            "IMD–control and control–control, 3 conditions each")

    # ------------------------------------------------------------ figure
    fig = ps.figure("D2")
    ax = fig.add_axes([0.08, 0.34, 0.91, 0.42])
    xs, labels = [], []
    for i, k in enumerate(CLASSES):
        for j, c in enumerate(ps.CONDS):
            x = i * 3.6 + j
            r = s.loc[(k, c)]
            ax.plot([x, x], [r.pseudo_q025, r.pseudo_q975], color=ps.GREY, lw=10, alpha=0.5,
                    solid_capstyle="butt")
            ax.plot([x - 0.22, x + 0.22], [r.pseudo_median] * 2, color=ps.GREY, lw=2.5)
            ax.plot(x, r.observed_median, marker="o", ms=13, mew=0, ls="", **STYLE[k])
            xs.append(x)
            labels.append(ps.COND_LABEL[c])
        ax.text(i * 3.6 + 1, 0.02, f"{k}\nn = {npairs[k]} pairs", ha="center", va="bottom", linespacing=1.1,
                transform=ax.get_xaxis_transform().__class__(ax.transData, fig.transFigure))
    ax.set_xticks(xs, labels)
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.6, 2 * 3.6 + 2.6)
    ax.set_ylim(0, 0.45)
    ax.set_yticks([0, 0.1, 0.2, 0.3, 0.4])
    ax.grid(axis="y", color="#EEEEEE", lw=1)
    ax.set_axisbelow(True)
    fig.text(0.02, 0.78, "Median Jaccard between traits' regulator sets", ha="left", va="bottom")
    handles = [Line2D([], [], marker="o", ms=13, mew=0, ls="", color=ps.TEXT, label="observed"),
               Patch(color=ps.GREY, alpha=0.5, label="matched random anchors (200 draws)")]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.0, 1.0), ncol=2,
               handletextpad=0.3, columnspacing=1.5)
    plotted = s.reset_index()[["pair_class", "condition", "n_pairs", "observed_median", "pseudo_median",
                               "pseudo_q025", "pseudo_q975", "frac_draws_ge_observed"]]
    ps.save(fig, "panel_D2", plotted)

    caption = (
        "Immune-mediated traits share more regulators with each other than their matched random genes do "
        "(no draw reaches the observed overlap), whereas overlap involving control traits is mostly reproduced. "
        f"Point, observed median Jaccard over pairs; grey, median (line) and 2.5–97.5% of {pj.N} pseudo-anchor "
        f"draws, pairing trait i's draw k with trait j's draw k+1. n = {npairs['IMD–IMD']} IMD–IMD, "
        f"{npairs['IMD–control']} IMD–control and {npairs['control–control']} control–control pairs "
        f"(same-study pairs excluded, as in panel G).")
    return num.rows, caption


if __name__ == "__main__":
    main()
