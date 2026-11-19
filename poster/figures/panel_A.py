"""Panel A - toy network (schematic) and, A2, how many genes each knockdown changes.

Left (schematic, editable): a row of 20 genes, 5 of them colocalised anchors
(navy, spread out), 4 of which have 2-3 small grey downstream targets; ordinary regulators (knockdowns) change 1-3 genes each,
mostly non-anchors; one broad-effect knockdown (a hub) changes 12 of the 20,
evenly spread, and so hits 3 anchors by chance (navy edges). Every edge is a
dashed arrow (knockdown effect, direct or indirect) with one absolute dash
pattern (DASH_MM / GAP_MM) and width >= 1.5 pt. Drawn with matplotlib shapes;
svg.fonttype = "none" keeps labels as <text>.

Right (A2, data): share of knockdowns that change at least k genes, per
culture condition (log-log, as Fig. 2.2A in vis/05_perturbation_graph.py), for
the number of genes changed used to rank hubs (n_total_de_genes) over the hub
population (on-target significant knockdowns in >= 50 cells,
data/DE_stats.suppl_table.csv). Hub cut-offs are computed with the pipeline's
hub_mask (nf_ldsc_pipeline/bin/hubs.py) and checked against the pipeline hub
list; by construction the top 10 / 5 / 1% lie above the horizontal lines.
"""

import contextlib
import io
import sys

import numpy as np
import pandas as pd
from matplotlib.patches import Circle, FancyArrowPatch

import poster_style as ps

sys.path.insert(0, str(ps.ROOT / "nf_ldsc_pipeline" / "bin"))
from hubs import hub_mask  # noqa: E402

SUPPL = ps.ROOT / "data" / "DE_stats.suppl_table.csv"
HUBS = ps.ROOT / "results" / "hub_lists" / "hub_lists" / "hubs_0.90-0.95-0.99.csv"
QUANT = {10: 0.90, 5: 0.95, 1: 0.99}
LINE = {"Rest": "-", "Stim8hr": "--", "Stim48hr": ":"}

MM_PT = 72 / 25.4


# ------------------------------------------------------------ schematic
GENE_X = np.linspace(10, 140, 20)          # middle row: 20 genes
ANCHORS = {2, 6, 11, 15, 18}               # spread out, not grouped
HUB_TO = [0, 2, 3, 5, 7, 8, 10, 11, 13, 15, 17, 19]   # 12 of 20, evenly spread -> hits anchors 2, 11, 15
REGS = [(15, [1, 3]), (38, [6, 7]), (58, [9]), (98, [12, 14]), (125, [17, 19])]   # (x, genes hit)
TARGETS = {6: [44, 56], 11: [72, 84, 96], 15: [106, 118], 18: [128, 140]}   # anchor -> target x (4 of 5 anchors)
R_GENE, R_REG, R_TGT = 2.6, 3.0, 1.6
DASH_MM, GAP_MM = 3.5, 1.8                 # absolute dash / gap length at print size (same for every edge)
LW_EDGE, LW_ANCHOR = 1.6, 2.4              # pt; >= 1.5 pt so dashes print


def node(ax, x, y, r, fc, ec="none"):
    ax.add_patch(Circle((x, y), r, fc=fc, ec=ec, lw=1.8, zorder=3))
    return x, y, r


def dashes(lw):
    """Dash pattern in units of line width (matplotlib scales patch dashes by lw), so every edge
    has the same absolute DASH_MM / GAP_MM whatever its width."""
    return (0, (DASH_MM * MM_PT / lw, GAP_MM * MM_PT / lw))


def edge(ax, a, b, color=ps.GREY, lw=LW_EDGE):
    """Dashed shaft with a solid arrowhead (a dashed outline would break up the head)."""
    ax.add_patch(FancyArrowPatch(a[:2], b[:2], arrowstyle="-", lw=lw, color=color, ls=dashes(lw),
                                 shrinkA=a[2] * MM_PT, shrinkB=b[2] * MM_PT + 1, zorder=2))
    ax.add_patch(FancyArrowPatch(a[:2], b[:2], arrowstyle="-|>", mutation_scale=10, lw=0, color=color,
                                 shrinkA=a[2] * MM_PT, shrinkB=b[2] * MM_PT + 1, zorder=2))


def schematic(ax):
    """A hub reaches anchors by chance: it changes 12 of 20 genes, 3 of which happen to be anchors."""
    yr, yg, yt = 118, 86, 58
    genes = [node(ax, x, yg, R_GENE, ps.NAVY) if i in ANCHORS else node(ax, x, yg, R_GENE, "white", ps.GREY)
             for i, x in enumerate(GENE_X)]
    for a, xs in TARGETS.items():                     # downstream targets: small, grey, thin edges
        for x in xs:
            edge(ax, genes[a], node(ax, x, yt, R_TGT, ps.GREY))
    for x, hits in REGS:
        r = node(ax, x, yr, R_REG, ps.TEXT)
        for g in hits:
            edge(ax, r, genes[g])
    hub = node(ax, 78, yr, 1.3 * R_REG, ps.TEXT)
    for g in HUB_TO:
        edge(ax, hub, genes[g], color=ps.NAVY if g in ANCHORS else ps.GREY,
             lw=LW_ANCHOR if g in ANCHORS else LW_EDGE)
    ax.text(8, 132, "regulators", va="center")
    ax.text(84, 131, "broad-effect\nknockdown", va="center", linespacing=1.05)
    ax.text(2, yt, "targets", va="center")
    edge(ax, (5, 42, 0), (19, 42, 0))
    ax.text(22, 42, "effect of knockdown\n(direct or indirect)", va="center", linespacing=1.05)
    node(ax, 12, 26, R_GENE, ps.NAVY)
    ax.text(18, 26, "colocalised (anchor) genes", va="center")
    node(ax, 12, 13, R_GENE, "white", ps.GREY)
    ax.text(18, 13, "other genes", va="center")


# ------------------------------------------------------------ A2 data
def population():
    p = pd.read_csv(SUPPL, usecols=["culture_condition", "target_contrast", "target_contrast_gene_name",
                                    "n_cells_target", "n_total_de_genes", "ontarget_significant"])
    return p[(p.ontarget_significant == True) & (p.n_cells_target >= 50)]  # noqa: E712


def main():
    num = ps.Numbers("A")
    pop = population()
    pipe = pd.read_csv(HUBS)
    n = pop.n_total_de_genes.to_numpy()
    cond = pop.culture_condition.to_numpy()
    cut, diffs = {}, []
    sym = dict(zip(pop.target_contrast, pop.target_contrast_gene_name))
    for pct, q in QUANT.items():
        with contextlib.redirect_stdout(io.StringIO()):
            hub = hub_mask(np.ones(len(pop), bool), n, cond, pop.target_contrast_gene_name.to_numpy(), q, "")
        for c in ps.CONDS:
            mine = set(pop.target_contrast[hub & (cond == c)])
            ref = set(pipe[(pipe.culture_condition == c) & ((pipe["quantile"] - q).abs() < 1e-9)].cis_ensg)
            assert len(mine ^ ref) <= 3, (pct, c)   # local table is a near-copy of the pipeline's h5ad population
            if mine != ref:
                diffs.append(f"top {pct}% {ps.COND_LABEL[c]}: only here {sorted(sym.get(g, g) for g in mine - ref)}, "
                             f"only pipeline {sorted(sym.get(g, g) for g in ref - mine)}")
            cut[(pct, c)] = np.quantile(n[cond == c], q)
    src = ps.rel(SUPPL)
    num.add("hub sets vs pipeline hub list", "identical at 1% and 5%; " + "; ".join(diffs), ps.rel(HUBS),
            "cis_ensg", "hub_mask on the local supplementary table vs results/hub_lists (pipeline, from the h5ad); "
            "same differences as figures/hub_exclusion/data/ov_hub_crosscheck.csv")
    de = pd.read_csv(ps.LDSC / "DE_results.csv", usecols=["culture_condition", "cis_ensg", "trans_ensg", "logFC"])
    de = de[(de.logFC.abs() >= 0.5) & (de.cis_ensg != de.trans_ensg)]   # the gene-set builder's edges
    n_edge = de.groupby("culture_condition").cis_ensg.nunique()
    for c in ps.CONDS:
        x = n[cond == c]
        num.add(f"{ps.COND_LABEL[c]}: knockdowns (on-target, ≥ 50 cells) | ≥ 1 gene changed | ≥ 1 edge in network",
                f"{len(x):,} | {(x > 0).sum():,} | {n_edge[c]:,}", f"{src}; {ps.rel(ps.LDSC / 'DE_results.csv')}",
                "ontarget_significant, n_cells_target, n_total_de_genes; cis_ensg",
                "rows passing filters; n_total_de_genes > 0; distinct cis_ensg after |logFC| >= 0.5, no self-edges")
        num.add(f"{ps.COND_LABEL[c]}: genes changed, median | max", f"{np.median(x):.0f} | {x.max():,}", src,
                "n_total_de_genes", "over knockdowns passing filters")
        num.add(f"{ps.COND_LABEL[c]}: hub cut-off, top 10 / 5 / 1% (hub iff genes changed > cut-off)",
                " / ".join(f"{cut[(p, c)]:.0f}" for p in QUANT), src, "n_total_de_genes",
                "np.quantile per condition (hubs.hub_mask); hub sets equal the pipeline hub list")

    # ------------------------------------------------------------ figure
    fig = ps.figure("A")
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, ps.WIDTH_MM)
    ax.set_ylim(0, ps.HEIGHT_MM["A"])
    ax.axis("off")
    schematic(ax)

    a2 = fig.add_axes([0.66, 0.20, 0.32, 0.60])
    for c in ps.CONDS:
        k = np.sort(n[cond == c])
        share = 100 * (1 - np.arange(len(k)) / len(k))     # % of knockdowns with >= k genes changed
        keep = k > 0
        a2.step(k[keep], share[keep], where="post", color=ps.TEXT, ls=LINE[c], lw=2.5)
    xmax = 10 ** np.ceil(np.log10(n.max()))
    # labels where the curves are not: 10% at the right, 5% and 1% at the left below their lines
    for pct, x, ha, va in [(10, xmax * 0.9, "right", "bottom"), (5, 1.3, "left", "top"),
                           (1, 1.3, "left", "top")]:
        a2.axhline(pct, color=ps.NAVY, lw=1.2, ls="--")
        a2.text(x, pct * (1.1 if va == "bottom" else 0.9), f"top {pct}%", ha=ha, va=va, color=ps.NAVY)
    a2.set_xscale("log")
    a2.set_yscale("log")
    a2.set_xlim(1, xmax)
    a2.set_ylim(0.01, 100)
    a2.set_xticks([1, 10, 100, 1000], ["1", "10", "100", "1,000"])
    a2.set_yticks([0.01, 1, 100], ["0.01", "1", "100"])
    a2.minorticks_off()
    a2.set_xlabel("Genes changed, k")
    fig.text(0.62, 0.95, "Knockdowns changing\n≥ k genes (%)", va="top", linespacing=1.1)
    ps.save(fig, "panel_A")

    nk = " / ".join(f"{(cond == c).sum():,}" for c in ps.CONDS)
    caption = (
        "A knockdown that changes thousands of genes is a regulator of almost any gene set, so its link to "
        "colocalised genes says little about any single disease; right, share of knockdowns changing at least k "
        f"genes, with the top 10, 5 and 1% marked (n = {nk} knockdowns at Rest / 8 h / 48 h).")
    return num.rows, caption


if __name__ == "__main__":
    main()
