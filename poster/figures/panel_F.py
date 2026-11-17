"""Panel F (chapter use; not in the poster layout) - in-degree vs baseline expression.

In-degree of a gene = number of knockdowns that change it in the deg0
Perturb-seq network (edges padj < 0.05, |z| >= 2 from the pipeline, plus
|logFC| >= 0.5 and no self-edges, as the gene-set builder applies). Genes
measured in the screen but never changed get in-degree 0. Genes are split into
20 equal-count bins of log10 baseline expression per condition; point = mean
in-degree, bar = t-based 95% CI of the mean.

Inputs: results/ldsc/<deg0>/DE_results.csv (pipeline edge table) and
data/screen_expression.tsv (median DESeq2 baseMean across contrasts per gene
and condition; the permutation pipeline's BUILD_EXPRESSION output, also used
for null-anchor matching). In-degrees are checked against
figures/deg0/data/degrees.csv.
"""

import numpy as np
import pandas as pd
from scipy import stats

import poster_style as ps

N_BINS = 20
LINE = {"Rest": "-", "Stim8hr": "--", "Stim48hr": ":"}
SHADE = {"Rest": ps.NAVY, "Stim8hr": ps.TEXT, "Stim48hr": ps.GREY}


def in_degree():
    de = pd.read_csv(ps.LDSC / "DE_results.csv", usecols=["culture_condition", "cis_ensg", "trans_ensg", "logFC"])
    de = de[(de.logFC.abs() >= 0.5) & (de.cis_ensg != de.trans_ensg)]
    deg = de.groupby(["culture_condition", "trans_ensg"]).cis_ensg.nunique().rename("in_degree")
    assert len(de) == deg.sum(), "duplicate knockdown-gene edges"
    return deg.reset_index().rename(columns={"culture_condition": "condition", "trans_ensg": "gene"})


def main():
    num = ps.Numbers("F")
    expr = pd.read_csv(ps.EXPR, sep="\t")
    deg = in_degree()
    assert deg.merge(expr, on=["condition", "gene"]).shape[0] == len(deg), "changed gene missing from expression"
    df = expr.merge(deg, on=["condition", "gene"], how="left").fillna({"in_degree": 0})
    ref = pd.read_csv(ps.ROOT / "figures/deg0/data/degrees.csv").query("direction == 'in'")
    for c in ps.CONDS:
        a, b = df[(df.condition == c) & (df.in_degree > 0)].in_degree, ref[ref.culture_condition == c].degree
        assert len(a) == len(b) and a.median() == b.median() and a.max() == b.max()

    src = f"{ps.rel(ps.LDSC / 'DE_results.csv')} + {ps.rel(ps.EXPR)}"
    rows = []
    for c in ps.CONDS:
        g = df[df.condition == c].copy()
        num.add(f"{ps.COND_LABEL[c]}: measured genes (in-degree 0)", f"{len(g)} ({int((g.in_degree == 0).sum())})",
                src, "gene, base_mean; trans_ensg", "rows in expression table; genes with no incoming edge")
        rho = stats.spearmanr(g.base_mean, g.in_degree)
        num.add(f"{ps.COND_LABEL[c]}: Spearman rho, in-degree vs baseline expression", f"{rho.statistic:.2f}",
                src, "in_degree, base_mean", f"scipy.stats.spearmanr over n = {len(g)} genes")
        g["bin"] = pd.qcut(np.log10(g.base_mean), N_BINS, labels=False)
        for b, gb in g.groupby("bin"):
            m, se, n = gb.in_degree.mean(), gb.in_degree.std(ddof=1) / np.sqrt(len(gb)), len(gb)
            h = stats.t.ppf(0.975, n - 1) * se
            rows.append(dict(condition=c, bin=b, n=n, expr_median=gb.base_mean.median(),
                             mean_in_degree=m, ci_lo=m - h, ci_hi=m + h))
    binned = pd.DataFrame(rows)
    for c in ps.CONDS:
        bc = binned[binned.condition == c]
        num.add(f"{ps.COND_LABEL[c]}: mean in-degree, lowest vs highest expression bin",
                f"{bc.mean_in_degree.iloc[0]:.1f} (95% CI {bc.ci_lo.iloc[0]:.1f}–{bc.ci_hi.iloc[0]:.1f}) vs "
                f"{bc.mean_in_degree.iloc[-1]:.1f} (95% CI {bc.ci_lo.iloc[-1]:.1f}–{bc.ci_hi.iloc[-1]:.1f})",
                src, "in_degree, base_mean", f"{N_BINS} equal-count bins of log10 base_mean; t-based CI")
    num.add("genes per bin, range", f"{binned.n.min()}–{binned.n.max()}", src, "", "pd.qcut")
    low = binned[binned.bin < N_BINS // 2]  # lower half of genes by expression
    peak = low.loc[low.groupby("condition").mean_in_degree.idxmax()].set_index("condition")
    peak_txt = num.add("peak bin in the lower half of genes: median expression (Rest / 8 h / 48 h)",
                       " / ".join(f"{peak.expr_median[c]:.0f}" for c in ps.CONDS), src, "base_mean",
                       "median base_mean of the bin with max mean in-degree among bins 0-9")
    first = binned[binned.bin == 0].set_index("condition").mean_in_degree
    rise_txt = num.add("fold rise, lowest-expression bin to that peak (Rest / 8 h / 48 h)",
                       " / ".join(f"{peak.mean_in_degree[c] / first[c]:.1f}" for c in ps.CONDS), src,
                       "in_degree", "peak bin mean / first bin mean")
    top = binned[binned.bin == N_BINS - 1].set_index("condition").mean_in_degree
    mid_min = binned[binned.bin >= N_BINS // 2].groupby("condition").mean_in_degree.min()
    num.add("upper half: minimum bin mean vs top bin mean (Rest / 8 h / 48 h)",
            " / ".join(f"{mid_min[c]:.1f} vs {top[c]:.1f}" for c in ps.CONDS), src, "in_degree",
            "min over bins 10-19 vs bin 19")
    rho_txt = " to ".join(f"{v:.2f}".replace("-", "−") for v in sorted(
        stats.spearmanr(df[df.condition == c].base_mean, df[df.condition == c].in_degree).statistic
        for c in ps.CONDS)[::2])

    # ------------------------------------------------------------ figure
    fig = ps.figure("F")
    ax = fig.add_axes([0.10, 0.20, 0.87, 0.52])
    for c in ps.CONDS:
        bc = binned[binned.condition == c]
        ax.errorbar(bc.expr_median, bc.mean_in_degree, yerr=[bc.mean_in_degree - bc.ci_lo, bc.ci_hi - bc.mean_in_degree],
                    color=SHADE[c], ls=LINE[c], marker=ps.COND_MARKER[c], ms=9, lw=2.5, capsize=0,
                    label=ps.COND_LABEL[c])
    ax.set_xscale("log")
    ax.xaxis.set_major_formatter(lambda v, _: f"{v:g}")
    ax.set_ylim(0, None)
    ax.set_xlabel("Baseline expression of the gene (normalised count, log scale)")
    fig.text(0.02, 0.77, "Knockdowns that change the gene (mean in-degree)", ha="left")
    fig.legend(loc="upper left", bbox_to_anchor=(0.0, 1.0), ncol=3, frameon=False)
    ps.save(fig, "chapter/panel_F", binned)

    caption = (
        f"A gene's in-degree in the Perturb-seq network depends strongly but not monotonically on its baseline "
        f"expression: it rises {rise_txt}-fold (Rest / 8 h / 48 h) from the least-expressed genes to a peak at "
        f"about {peak_txt} normalised counts, falls across most of the upper half, and rises again in the most "
        f"highly expressed genes (overall Spearman ρ {rho_txt}). The rise among weakly "
        f"expressed genes is consistent with limited power to detect their changes; the fall at higher expression "
        f"is not explained by power and may reflect the |log fold change| ≥ 0.5 edge filter (not tested). "
        f"Mean in-degree in {N_BINS} equal-sized bins of baseline expression with 95% CIs; n = {len(df) // 3:,} "
        "measured genes per condition; in-degree = number of knockdowns with |log fold change| ≥ 0.5, "
        "adjusted p < 0.05 and |z| ≥ 2 on the gene.")
    return num.rows, caption


if __name__ == "__main__":
    main()
