"""Panel A - A1 regulators and A2 targets of coloc genes (schematic) and, right (A3), how many genes
each knockdown changes.

Left (schematic, editable): A1, a row of 10 genes, 3 of them coloc genes (navy);
4 ordinary knockdowns (teal) change 1-2 genes each; one broad knockdown (teal,
larger) changes 7 of the 10, 2 of them coloc genes (navy edges). A2, the 3 coloc
genes each with 2-3 small grey targets. Every edge is a dashed arrow (knockdown
effect, direct or indirect) with one absolute dash pattern (DASH_MM / GAP_MM)
and width >= 1.5 pt. Drawn with matplotlib shapes; svg.fonttype = "none" keeps
labels as <text>. Also logs the coloc gene counts used in the Introduction.

Right (A3, data): share of knockdowns that change at least k genes, per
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


# ------------------------------------------------------------ schematic (A1 regulators, A2 targets)
GENE_X = np.linspace(10, 145, 10)          # A1 bottom row: 10 genes
COLOC = {1, 4, 8}                          # 3 coloc genes, spread out
KD = [(12, [0, 2]), (40, [3, 4]), (115, [7]), (142, [8, 9])]   # ordinary knockdowns: (x, genes changed)
BROAD_X, BROAD_TO = 78, [0, 1, 3, 5, 6, 8, 9]                  # 7 of 10 genes, 2 of them coloc genes (1, 8)
A2_TARGETS = {25: [12, 25, 38], 75: [65, 85], 125: [112, 125, 138]}   # coloc gene x -> target x
R_GENE, R_REG, R_TGT = 2.6, 3.0, 1.6
DASH_MM, GAP_MM = 3.5, 1.8                 # absolute dash / gap length at print size (same for every edge)
LW_EDGE, LW_ANCHOR = 1.6, 2.4              # pt; >= 1.5 pt so dashes print; LW_ANCHOR: broad -> coloc edges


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
    """A1: knockdowns that change coloc genes are their regulators; one broad knockdown changes 7 of
    10 genes, 2 of them coloc genes (navy edges). A2: the targets of each coloc gene. Legend below."""
    lab = dict(va="center", linespacing=1.05)
    # A1 - regulators
    ax.text(2, 156, "regulators = knockdowns that\nchange a coloc gene", **lab)
    yk, yg = 131, 105
    genes = [node(ax, x, yg, R_GENE, ps.NAVY) if i in COLOC else node(ax, x, yg, R_GENE, "white", ps.GREY)
             for i, x in enumerate(GENE_X)]
    for x, hits in KD:
        k = node(ax, x, yk, R_REG, ps.TEAL)
        for g in hits:
            edge(ax, k, genes[g])
    b = node(ax, BROAD_X, yk, 1.3 * R_REG, ps.TEAL)
    for g in BROAD_TO:
        edge(ax, b, genes[g], color=ps.NAVY if g in COLOC else ps.GREY, lw=LW_ANCHOR if g in COLOC else LW_EDGE)
    ax.text(BROAD_X, 141, "broad knockdown", ha="center", va="center")
    # A2 - targets
    ax.text(2, 84, "targets = genes that change when a\ncoloc gene is knocked down", **lab)
    for xc, xs in A2_TARGETS.items():
        c = node(ax, xc, 66, R_GENE, ps.NAVY)
        for x in xs:
            edge(ax, c, node(ax, x, 44, R_TGT, ps.GREY))
    # legend
    for x, args, t in [(5, (R_GENE, ps.NAVY), "coloc gene"), (60, (R_GENE, "white", ps.GREY), "other gene"),
                       (115, (R_TGT, ps.GREY), "target")]:
        node(ax, x, 28, *args)
        ax.text(x + 5, 28, t, va="center")
    node(ax, 5, 17, R_REG, ps.TEAL)
    ax.text(10, 17, "knockdown (regulator)", va="center")
    edge(ax, (1, 6, 0), (14, 6, 0))
    ax.text(17, 6, "effect of knockdown (direct or indirect)", va="center")


# ------------------------------------------------------------ A2 data
def coloc_genes(num):
    """Coloc genes (S-LDSC H4 gene sets; identical in all conditions): union over traits, for the Introduction."""
    d = ps.diseases()
    sets = {(st, c): {x.strip() for x in open(ps.LDSC / "gene_sets" / f"{st}_{c}_H4_genes.txt") if x.strip()}
            for st in d.index for c in ps.CONDS}
    assert all(sets[(st, "Rest")] == sets[(st, c)] for st in d.index for c in ps.CONDS)
    src = ps.rel(ps.LDSC / "gene_sets") + "/<study>_<cond>_H4_genes.txt"
    for lab, keep in [(f"all {len(d)} traits", d.index),
                      (f"{(d.group == 'IMD').sum()} IMDs only", d.index[d.group == "IMD"])]:
        num.add(f"coloc genes, union over {lab}", len(set().union(*(sets[(st, 'Rest')] for st in keep))), src,
                "Ensembl IDs", "distinct genes over traits; same in Rest / 8 h / 48 h")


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
    coloc_genes(num)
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

    a2 = fig.add_axes([0.68, 0.18, 0.30, 0.66])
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
    fig.text(0.64, 0.985, "Knockdowns changing\n≥ k genes (%)", va="top", linespacing=1.1)
    ps.save(fig, "panel_A")

    nk = " / ".join(f"{(cond == c).sum():,}" for c in ps.CONDS)
    caption = (
        "A knockdown that changes thousands of genes regulates coloc genes of many diseases at once: real "
        "regulation, but not specific to any one disease. Right: share of knockdowns changing at least k genes; "
        f"top 10, 5 and 1% marked (n = {nk} knockdowns, Rest / 8 h / 48 h).")
    return num.rows, caption


if __name__ == "__main__":
    main()
