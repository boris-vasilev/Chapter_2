"""Panel A - toy network (schematic) and, A2, how many genes each knockdown changes.

Left (schematic, editable): anchor genes of two traits (blue: an immune-mediated
disease, orange: a non-IMD control), their upstream regulators (knockdowns
that change an anchor), downstream targets (genes changed when an anchor is
knocked down), and one hub regulator that changes anchors of both traits and
many other genes. Drawn with matplotlib shapes; svg.fonttype = "none" keeps
labels as <text>.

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
NODE = ps.TEXT
MM_PT = 72 / 25.4


# ------------------------------------------------------------ schematic
def node(ax, x, y, r, color):
    ax.add_patch(Circle((x, y), r, fc=color, ec="none", zorder=3))
    return x, y, r


def edge(ax, a, b, color=NODE, lw=1.8):
    ax.add_patch(FancyArrowPatch(a[:2], b[:2], arrowstyle="-|>", mutation_scale=14, lw=lw, color=color,
                                 shrinkA=a[2] * MM_PT, shrinkB=b[2] * MM_PT + 1, zorder=2))


def schematic(ax):
    yr, ya, yt = 110, 68, 24
    blue = [node(ax, x, ya, 4.5, ps.IMD) for x in (68, 82, 96)]
    orange = [node(ax, x, ya, 4.5, ps.CONTROL) for x in (112, 126, 140)]
    regs = [node(ax, x, yr, 3, NODE) for x in (66, 80, 128, 142)]
    hub = node(ax, 104, yr + 4, 8, ps.NAVY)
    targets = [node(ax, x, yt, 3, NODE) for x in (74, 88, 120, 134)]
    for r, a in [(0, 0), (1, 1), (1, 2), (2, 4), (3, 5)]:
        edge(ax, regs[r], (blue + orange)[a])
    for a in blue + orange:
        edge(ax, hub, a, color=ps.NAVY, lw=2)
    for ang in np.linspace(25, 155, 9):           # the hub's many other target genes
        t = node(ax, hub[0] + 17 * np.cos(np.radians(ang)), hub[1] + 13 * np.sin(np.radians(ang)), 1.2, ps.NAVY)
        edge(ax, hub, t, color=ps.NAVY, lw=1.2)
    for a, ts in [(blue[1], targets[:2]), (orange[1], targets[2:])]:
        for t in ts:
            edge(ax, a, t)
    ax.text(2, yr, "regulators", va="center")
    ax.text(2, ya, "anchors\n(colocalised)", va="center", linespacing=1.1)
    ax.text(2, yt, "targets", va="center")
    ax.text(84, hub[1] + 8, "hub", ha="right", va="center", color=ps.NAVY)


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
        "Expanding colocalised genes through a Perturb-seq network: regulators are knockdowns that change an "
        "anchor's expression, targets are genes an anchor's knockdown changes. A hub changes so many genes that "
        "it reaches anchors of unrelated traits (blue, an immune-mediated disease; orange, a non-IMD control). "
        f"Right: share of knockdowns changing at least k genes (log scales; solid Rest, dashed 8 h, dotted 48 h; "
        f"n = {nk} knockdowns); dashed lines mark the top 10, 5 and 1% removed as hubs in panel G.")
    return num.rows, caption


if __name__ == "__main__":
    main()
