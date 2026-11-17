"""Panel G - removing the knockdowns that change the most genes ("hubs").

Per culture condition, the top 1 / 5 / 10% of knockdowns by number of genes
changed (n_total_de_genes) are removed from the network and every gene set is
rebuilt.
Top: median Jaccard index between traits' regulator sets, per pair class,
after removing hubs (coloured) or the same number of random knockdowns
(grey: median and 2.5-97.5% band over 50 random removals).
Bottom: median regulator-set tau* over traits from the S-LDSC refits with hubs
removed, IMD vs non-IMD control. There is no random-removal refit.

Inputs (figures/hub_exclusion/data/):
  ov_1b_summary.csv  (vis/hub_exclusion/ov_01_overlap.py)
  ov_1c_summary.csv  (same; median regulator-set size, caption only)
  h2b_summary.csv    (vis/hub_exclusion/04_fig_h2_heritability.py)
Hub counts: results/hub_lists/hub_lists/hubs_0.90-0.95-0.99.csv (pipeline hub list).
"""

import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

import poster_style as ps

PCTS = [0, 1, 5, 10]
QUANT = {1: 0.99, 5: 0.95, 10: 0.90}
CLASSES = ["IMD–IMD", "IMD–control", "control–control"]
STYLE = {"IMD–IMD": dict(color=ps.IMD, ls="-", mfc=ps.IMD),
         "IMD–control": dict(color=ps.IMD, ls="--", mfc=ps.IMD, fillstyle="left", markerfacecoloralt=ps.CONTROL),
         "control–control": dict(color=ps.CONTROL, ls="-", mfc=ps.CONTROL)}
HUBS = ps.ROOT / "results" / "hub_lists" / "hub_lists" / "hubs_0.90-0.95-0.99.csv"


def main():
    num = ps.Numbers("G")
    ov = pd.read_csv(ps.HX / "ov_1b_summary.csv")
    size = pd.read_csv(ps.HX / "ov_1c_summary.csv").set_index(["pct_removed", "condition"])
    t = pd.read_csv(ps.HX / "h2b_summary.csv").query("set_type == 'Regulators' and condition != 'all'")
    t["group"] = t.group.map({"IMD": "IMD", "non-IMD": "control"})
    hubs = pd.read_csv(HUBS)
    so, sc, st = (ps.rel(ps.HX / f) for f in ("ov_1b_summary.csv", "ov_1c_summary.csv", "h2b_summary.csv"))

    for p in PCTS[1:]:
        h = hubs[(hubs["quantile"] - QUANT[p]).abs() < 1e-9].groupby("culture_condition").size()
        num.add(f"hubs removed at top {p}% (Rest / 8 h / 48 h)", " / ".join(str(h[c]) for c in ps.CONDS),
                ps.rel(HUBS), "culture_condition, quantile", "rows per quantile x condition")
    npairs = ov[ov.pct_removed == 0].groupby("pair_class").n_pairs.first()
    assert (ov.groupby("pair_class").n_pairs.nunique() == 1).all()
    for k in CLASSES:
        num.add(f"pairs, {k}", int(npairs[k]), so, "n_pairs", "same at every threshold and condition")
    num.add("random removals per threshold x condition", 50, "vis/hub_exclusion/ov_common.py", "N_RANDOM",
            "constant in the generating script")
    ii = ov[ov.pair_class == "IMD–IMD"].set_index(["pct_removed", "condition"])
    j0, jh, jr = (" / ".join(f"{v[c]:.2f}" for c in ps.CONDS)
                  for v in (ii.hub.xs(0), ii.hub.xs(10), ii.random_median.xs(10)))
    num.add("IMD–IMD median Jaccard (Rest / 8 h / 48 h): all kept | top 10% hubs removed | same number random",
            f"{j0} | {jh} | {jr}", so, "hub, random_median", "median over pairs; random = median over 50 removals")
    for k in CLASSES:
        g = ov[ov.pair_class == k].set_index(["pct_removed", "condition"])
        num.add(f"{k}: median Jaccard, hubs removed, 0/1/5/10% (Rest | 8 h | 48 h)", " | ".join(
            " / ".join(f"{g.hub[(p, c)]:.2f}" for p in PCTS) for c in ps.CONDS), so, "hub", "median over pairs")
        num.add(f"{k}: random removal 95% band at 10% (Rest | 8 h | 48 h)", " | ".join(
            f"{g.random_q025[(10, c)]:.2f}–{g.random_q975[(10, c)]:.2f}" for c in ps.CONDS), so,
            "random_q025, random_q975", "2.5-97.5% of per-removal medians over 50 removals")
    s0, s10 = (" / ".join(f"{size.hub[(p, c)]:.1f}" for c in ps.CONDS) for p in (0, 10))
    num.add("median regulator set, % of knockdowns with an effect: 0% | 10% hubs removed (Rest / 8 h / 48 h)",
            f"{s0} | {s10}", sc, "hub (median_set_pct)", "median over traits")
    tau = {}
    for g_ in ["IMD", "control"]:
        s = t[t.group == g_].set_index(["condition", "pct_excluded"])
        tau[g_] = s
        num.add(f"{g_}: median regulator tau* 0/1/5/10% (Rest | 8 h | 48 h)", " | ".join(
            " / ".join(f"{s.median_tau_star[(c, p)]:.2f}" for p in PCTS) for c in ps.CONDS),
            st, "median_tau_star", "median over fitted sets")
        num.add(f"{g_}: fitted regulator sets per condition, 0/1/5/10%", " | ".join(
            " / ".join(str(s.n_fitted[(c, p)]) for p in PCTS) for c in ps.CONDS)
            + f" (of {int(s.n_sets.iloc[0])})", st, "n_fitted, n_sets", "from file")
    cf = t[t.group == "control"].n_fitted
    ctl_fit = f"{cf.min()}–{cf.max()}" if cf.min() != cf.max() else str(cf.min())
    assert (t[t.group == "IMD"].n_fitted == 12).all()
    sgn = lambda v: f"{v + 0.0:.2f}".replace("-0.00", "0.00").replace("-", "−")   # no "-0.00"
    t0, t10 = (" / ".join(sgn(tau["IMD"].median_tau_star[(c, p)]) for c in ps.CONDS) for p in (0, 10))

    # ------------------------------------------------------------ figure
    fig = ps.figure("G")
    axes = fig.subplots(2, 3, sharex=True, sharey="row",
                        gridspec_kw=dict(left=0.15, right=0.99, top=0.71, bottom=0.25, wspace=0.08, hspace=0.2))
    xs = list(range(len(PCTS)))
    for j, c in enumerate(ps.CONDS):
        top, bot = axes[0, j], axes[1, j]
        for k in CLASSES:
            g = ov[(ov.pair_class == k) & (ov.condition == c)].set_index("pct_removed").loc[PCTS]
            top.fill_between(xs, g.random_q025, g.random_q975, color=ps.GREY, alpha=0.3, lw=0)
            top.plot(xs, g.random_median, color=ps.GREY, lw=2, ls=STYLE[k]["ls"])
            top.plot(xs, g.hub, marker="o", ms=10, mew=0, lw=2.5, **STYLE[k])
        for g_ in ["IMD", "control"]:
            s = t[(t.group == g_) & (t.condition == c)].set_index("pct_excluded").loc[PCTS]
            bot.plot(xs, s.median_tau_star, "o-", ms=10, color=ps.GROUP_COLOR[g_], lw=2.5)
        bot.axhline(0, color=ps.NAVY, lw=1.5, ls="--", zorder=0)
        top.set_title(ps.COND_LABEL[c], pad=8)
        bot.set_xticks(xs, [str(p) for p in PCTS])
    axes[0, 0].set_ylim(0, None)
    for ax, lab in [(axes[0, 0], "Jaccard"), (axes[1, 0], "Median τ*")]:
        p = ax.get_position()
        fig.text(0.012, (p.y0 + p.y1) / 2, lab, rotation=90, ha="left", va="center")
    fig.supxlabel("Top % of knockdowns removed,\nranked by number of genes changed", y=0.01)

    handles = [Line2D([], [], marker="o", ms=10, lw=2.5, label=k, **STYLE[k]) for k in CLASSES]
    handles.append(Patch(color=ps.GREY, alpha=0.5, label="random removal"))
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.0, 1.0), ncol=2,
               handletextpad=0.3, columnspacing=1.2)
    plotted = pd.concat([ov.assign(panel="overlap"), t.assign(panel="tau_star")], ignore_index=True)
    ps.save(fig, "panel_G", plotted)

    caption = (
        f"Removing the knockdowns that change the most genes (hubs) shrinks the overlap between traits' regulator "
        f"sets, whereas removing the same number of random knockdowns does not: median Jaccard index between "
        f"immune-mediated traits (Rest / 8 h / 48 h) falls from {j0} to {jh} with the top 10% of hubs removed, "
        f"against {jr} after random removal. Immune-mediated regulator τ* falls from {t0} to {t10}, consistent with "
        f"hubs carrying much of the signal; but no S-LDSC refit with random removal exists and the median "
        f"regulator set shrinks from {s0}% to {s10}% of knockdowns, so the τ* decline may partly reflect smaller "
        f"sets. Grey, median and 2.5–97.5% band over 50 random removals; τ* medians over traits have no CI "
        f"(blue, 12 immune-mediated traits; orange, {ctl_fit} of 6 non-IMD control traits with a regulator "
        f"estimate). n = {npairs['IMD–IMD']} IMD–IMD, {npairs['IMD–control']} IMD–control and "
        f"{npairs['control–control']} control–control pairs; pairs of GWAS from the same study are excluded "
        f"(IBD, Crohn's disease and ulcerative colitis; the two asthma and the two rheumatoid arthritis GWAS).")
    return num.rows, caption


if __name__ == "__main__":
    main()
