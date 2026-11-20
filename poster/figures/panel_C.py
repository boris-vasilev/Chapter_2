"""Panel C - observed heritability enrichment vs property-matched null anchors.

For each permutation run (trait x condition) and gene set, the 200 null
expansions (pseudo-anchors matched on expression, in- and out-degree, then
expanded with the same rules) are drawn as grey points with their 2.5-97.5%
range; the observed set is a coloured point with its S-LDSC 95% CI.

Input: PERM/<study>_<cond>/permutation_ldsc_perperm.csv (one row per draw).
Cross-check: PERM/summary_all.csv (real value, empirical p).
"""

import numpy as np
import pandas as pd

import poster_style as ps

SETS = [("anchors", "Coloc genes"), ("regulators", "Regulators"), ("targets", "Targets")]
FLOOR = 0.1  # null / CI values below this are drawn at the axis floor


def load():
    d = ps.diseases()
    runs = []
    for f in sorted(ps.PERM.glob("*_*/permutation_ldsc_perperm.csv")):
        df = pd.read_csv(f)
        df["abbrev"] = df["study"].map(d["abbrev"])
        runs.append(df)
    df = pd.concat(runs)
    df["cond_i"] = df.condition.map(ps.CONDS.index)
    df = df.sort_values(["abbrev", "cond_i"], kind="stable")
    assert not (df["empty"].any() or df["dropped"].any()), "empty or dropped draws present"
    return df


def band_table(df, summ):
    """Observed vs null 2.5-97.5% band, per run x set (printed, logged)."""
    rows = []
    for (study, cond, s), g in df.groupby(["study", "condition", "set"], sort=False):
        real = g[g.is_real].iloc[0]
        null = g[~g.is_real].enrichment.to_numpy()
        lo, hi = np.quantile(null, [0.025, 0.975])
        ref = summ.query("study == @study and condition == @cond and set == @s").iloc[0]
        assert np.isclose(ref.real_enrichment, real.enrichment) and ref.n_perm_completed == len(null)
        rows.append(dict(trait=real.abbrev, condition=cond, set=s, n_null=len(null),
                         observed=real.enrichment, obs_ci_lo=real.enrichment - 1.96 * real.enrichment_se,
                         obs_ci_hi=real.enrichment + 1.96 * real.enrichment_se,
                         null_q025=lo, null_q975=hi, null_median=np.median(null),
                         inside_band=bool(lo <= real.enrichment <= hi),
                         empirical_p=ref.empirical_p_enrichment,
                         n_null_below_floor=int((null <= FLOOR).sum())))
    return pd.DataFrame(rows)


def main():
    num = ps.Numbers("C")
    df, summ = load(), pd.read_csv(ps.PERM / "summary_all.csv")
    bands = band_table(df, summ)
    src = ps.rel(ps.PERM) + "/<study>_<cond>/permutation_ldsc_perperm.csv"
    cols = "study, condition, set, is_real, enrichment, enrichment_se"

    n_traits = num.add("traits with a matched null", df.study.nunique(), src, "study", "unique")
    n_runs = num.add("runs (trait x condition)", df.groupby(["study", "condition"]).ngroups, src,
                     "study, condition", "unique pairs")
    n_draws = bands.n_null.unique()
    assert len(n_draws) == 1
    n_draws = num.add("null draws per run and set", int(n_draws[0]), src, "is_real == False",
                      "count per study x condition x set; identical for all")
    p_floor = 1 / (n_draws + 1)
    anchors = bands[bands.set == "anchors"]
    assert np.allclose(anchors.empirical_p, p_floor)
    num.add("anchor empirical p (all runs)", f"{p_floor:.3f}", ps.rel(ps.PERM / "summary_all.csv"),
            "empirical_p_enrichment", "(1 + #null >= observed) / (N + 1); equals the floor 1/201 in all runs")
    num.add("anchor observed enrichment, range", f"{anchors.observed.min():.1f}-{anchors.observed.max():.1f}",
            src, "enrichment (is_real)", "min-max over runs")
    num.add("anchor null median, range",
            f"{anchors.null_median.min():.2f}-{anchors.null_median.max():.2f}", src,
            "enrichment (null draws)", "median of 200 draws per run; min-max over runs")
    exp = bands[bands.set != "anchors"]
    n_in = num.add("expanded sets with observed inside null 2.5-97.5% band",
                   f"{int(exp.inside_band.sum())} of {len(exp)}", src, cols,
                   "np.quantile(null, [0.025, 0.975]) per run x set")
    outside = exp[~exp.inside_band]
    outside_txt = num.add("expanded sets above the null band",
                          "; ".join(f"{r.trait} {ps.COND_LABEL[r.condition]} {r.set}" for r in outside.itertuples()),
                          src, cols, "observed > null 97.5% quantile")
    num.add("null draws drawn at the 0.1 floor (all panels)", int(bands.n_null_below_floor.sum()), src,
            "enrichment", "count of null enrichment <= 0.1")

    print("\n  Observed vs null band (enrichment):")
    print(bands[["trait", "condition", "set", "observed", "null_q025", "null_median", "null_q975",
                 "inside_band", "empirical_p"]].round(3).to_string(index=False))

    # ------------------------------------------------------------ figure
    runs = list(df.groupby(["abbrev", "condition"], sort=False).groups)
    fig = ps.figure("C")
    axes = fig.subplots(len(runs), len(SETS), sharex="col",
                        gridspec_kw=dict(left=0.17, right=0.97, top=0.70, bottom=0.14,
                                         wspace=0.22, hspace=0.25))
    rng = np.random.default_rng(1)  # vertical jitter of null points only
    for j, (s, title) in enumerate(SETS):
        sub = df[df.set == s]
        hi = max(sub.enrichment.max(), (sub.enrichment + 1.96 * sub.enrichment_se)[sub.is_real].max())
        xmax = hi * 1.6  # end between decades so edge tick labels of adjacent columns don't touch
        xmin = max(FLOOR, 10 ** np.floor(np.log10(max(sub.enrichment.min(), FLOOR))))
        for i, (ab, cond) in enumerate(runs):
            ax = axes[i, j]
            g = sub[(sub.abbrev == ab) & (sub.condition == cond)]
            null = g[~g.is_real].enrichment.clip(lower=xmin)
            b = bands.query("trait == @ab and condition == @cond and set == @s").iloc[0]
            ax.axvspan(max(b.null_q025, xmin), b.null_q975, color=ps.GREY, alpha=0.25, lw=0)
            ax.scatter(null, rng.uniform(-0.3, 0.3, len(null)), s=10, color=ps.GREY, lw=0)
            real = g[g.is_real].iloc[0]
            lo = max(real.enrichment - 1.96 * real.enrichment_se, xmin)
            ax.errorbar(real.enrichment, 0, xerr=[[real.enrichment - lo],
                        [1.96 * real.enrichment_se]], fmt="o", ms=13, color=ps.IMD, lw=3, capsize=0)
            ax.axvline(1, color=ps.NAVY, lw=1.5, ls="--", zorder=0)
            ax.set_xscale("log", base=10)
            ax.set_xlim(xmin, xmax)
            ax.set_ylim(-0.6, 0.6)
            ax.set_yticks([0], [f"{ab}, {ps.COND_LABEL[cond]}"] if j == 0 else [""])
            ax.tick_params(axis="y", length=0)
            ax.spines["left"].set_visible(False)
            if i == 0:
                ax.set_title(title, pad=12)
        # plain numbers; the axis floor is labelled "≤" when null values were clamped there
        floor_lab = f"≤{xmin:g}" if (sub.enrichment < xmin).any() else f"{xmin:g}"
        axes[-1, j].xaxis.set_major_formatter(lambda v, _, m=xmin, fl=floor_lab:
                                              fl if np.isclose(v, m) else f"{v:g}")
    fig.supxlabel("Heritability enrichment (log scale)", y=0.02)

    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    handles = [Line2D([], [], marker="o", ls="", color=ps.GREY, ms=8, label="Matched null draws"),
               Line2D([], [], marker="o", color=ps.IMD, ms=13, lw=3, label="Observed (95% CI)"),
               Patch(color=ps.GREY, alpha=0.25, label="Middle 95% of null draws")]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.0, 1.0), ncol=2,
               handletextpad=0.4, columnspacing=1.5)
    fig.text(0.01, 0.80, f"n = {n_traits} traits, {n_runs} runs, {n_draws} draws each",
             ha="left", va="center")
    ps.save(fig, "panel_C", bands)

    caption = (
        "Coloc genes carry more heritability than every one of "
        f"{n_draws} sets of property-matched random genes (matched on baseline expression and "
        "number of regulators and targets in the Perturb-seq network), but the regulator and target "
        f"sets they expand to mostly do not: {n_in} expanded sets lie inside the middle 95% of null draws "
        f"(above it: {outside_txt}). "
        f"Grey, null draws; blue, observed with 95% CI; coloc genes p = {p_floor:.3f} (minimum attainable "
        f"with {n_draws} draws). n = {n_traits} immune-mediated traits (AITD, autoimmune thyroid disease; "
        f"COA, childhood-onset asthma), {n_runs} trait × condition runs; null values ≤ 0.1 drawn at 0.1.")
    return num.rows, caption


if __name__ == "__main__":
    main()
