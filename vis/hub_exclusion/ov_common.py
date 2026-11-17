"""Shared setup for the hub-removal overlap analysis (ov_*.py scripts).

Hub lists: results/hub_lists/hub_lists/hubs_0.90-0.95-0.99.csv only, written on
CSD3 by extract_de_results.py (hub_mask from nf_ldsc_pipeline/bin/hubs.py) from
the DE h5ad with --min-degs 0 --min-cells 50 --on-target. 0.99 = 1 %,
0.95 = 5 %, 0.90 = 10 % removed. hub_mask on the supplementary-table
population (ontarget_significant, n_cells_target >= 50) is kept only as a
cross-check (suppl_hub_lists; imported from the pipeline, not copied).

Graph: the deg0 DE_results.csv. Removing a knockdown drops every row with
that cis_ensg in that condition (it may still appear as a trans_ensg).
Regulator sets follow make_gene_sets_coloc.py: |logFC| >= 0.5, no
self-edges, >= 1 anchor hit, anchors = CD4 coloc PP.H4 > 0.8.
"""

import contextlib
import io
import os
import sys
from functools import lru_cache
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(HERE.parent), str(ROOT / "nf_ldsc_pipeline" / "bin")]
os.environ.setdefault("CH2_VARIANT", "deg0_cells50_ot1_p0.05_z2.0_lfc0.5_h40.8_k1-1_w10000_snp1000")

import numpy as np  # noqa: E402
import polars as pl  # noqa: E402

from hubs import hub_mask  # noqa: E402  (pipeline's hub definition)
from common import CONDS, DATA, RESULTS, load_coloc, load_diseases  # noqa: E402,F401

DEG0 = "deg0_cells50_ot1_p0.05_z2.0_lfc0.5_h40.8_k1-1_w10000_snp1000"
DEG0_DIR = RESULTS / "ldsc" / DEG0
HUBANNOT_CSV = RESULTS / "ldsc" / (DEG0 + "_hubannot0.95-0.975-0.99") / "hubs.csv"
HUB090_DE = RESULTS / "ldsc" / ("hub0.90_" + DEG0) / "DE_results.csv"
HUBS_CSV = RESULTS / "hub_lists" / "hub_lists" / "hubs_0.90-0.95-0.99.csv"
PSEUDO_DIR = RESULTS / "pseudo_anchor_sets" / DEG0
PERM_REF = RESULTS / "ldsc_permutation" / (DEG0 + "_bins4-5_knn20_seed42")
OUT = ROOT / "figures" / "hub_exclusion"
DOUT = OUT / "data"

QUANTILES = {1: 0.99, 5: 0.95, 10: 0.90}       # % removed -> quantile
PCTS = [0, 1, 5, 10]
N_RANDOM = 50
SEED = 42
MIN_ABS_LOGFC = 0.5
H4 = 0.8
MAIN_COND = "Stim8hr"
# hub_curve.py SAME_STUDY families; the IBD family already contains IBD-CD and
# IBD-UC (it also pairs CD with UC).
SAME_STUDY = [{"IBD_DeLange_28067908_1", "CD_DeLange_28067908_1", "UC_DeLange_28067908_1"},
              {"RA_Ishigaki_36333501_1", "RA_Ishigaki_36333501_2"},
              {"ASTCO_Ferreira_30929738_1", "ASTAO_Ferreira_30929738_1"}]
PAIR_CLASSES = ["IMD–IMD", "IMD–control", "control–control"]
HIGHLIGHT = ["AITD_Saevarsdottir_32581359_1", "ASTCO_Ferreira_30929738_1"]


def related(a, b):
    return any(a in fam and b in fam for fam in SAME_STUDY)


def pair_class(diseases, a, b):
    g = sorted(str(diseases.loc[s, "group"]) for s in (a, b))
    return {("IMD", "IMD"): "IMD–IMD", ("IMD", "non-IMD"): "IMD–control",
            ("non-IMD", "non-IMD"): "control–control"}[tuple(g)]


@lru_cache
def population():
    """Pre-hub population from the supplementary DE stats table."""
    return pl.read_csv(DATA / "DE_stats.suppl_table.csv", infer_schema_length=100000).filter(
        pl.col("ontarget_significant"), pl.col("n_cells_target") >= 50)


@lru_cache
def hub_lists():
    """{pct: {cond: frozenset(cis_ensg)}} from HUBS_CSV (the only source)."""
    h = pl.read_csv(HUBS_CSV)
    return {pct: {c: frozenset(h.filter((pl.col("quantile") - q).abs() < 1e-9,
                                        pl.col("culture_condition") == c)["cis_ensg"])
                  for c in CONDS} for pct, q in QUANTILES.items()}


@lru_cache
def suppl_hub_lists():
    """Cross-check only: hub_mask on the supplementary-table population."""
    p = population()
    n = p["n_total_de_genes"].to_numpy()
    cond = p["culture_condition"].to_numpy()
    genes = p["target_contrast_gene_name"].to_numpy()
    ensg = p["target_contrast"].to_numpy()
    mask = np.ones(len(p), bool)
    out = {}
    for pct, q in QUANTILES.items():
        with contextlib.redirect_stdout(io.StringIO()):   # hub_mask prints per call
            hub = hub_mask(mask, n, cond, genes, q, "hub list")
        out[pct] = {c: frozenset(ensg[hub & (cond == c)]) for c in CONDS}
    return out


@lru_cache
def de_raw():
    return pl.read_csv(DEG0_DIR / "DE_results.csv",
                       columns=["culture_condition", "cis_ensg", "trans_ensg", "logFC"])


@lru_cache
def edges(cond):
    """Edges used for the gene sets in one condition: (cis, trans) after
    |logFC| >= 0.5 and no self-edges."""
    return de_raw().filter(pl.col("culture_condition") == cond,
                           pl.col("logFC").abs() >= MIN_ABS_LOGFC,
                           pl.col("cis_ensg") != pl.col("trans_ensg")).select(
        "cis_ensg", "trans_ensg")


@lru_cache
def knockdowns(cond):
    """Knockdowns with >= 1 edge in this condition (distinct cis_ensg in
    DE_results.csv), sorted for reproducible sampling."""
    return tuple(sorted(de_raw().filter(pl.col("culture_condition") == cond)
                        ["cis_ensg"].unique()))


@lru_cache
def regulators_of(cond):
    """trans gene -> frozenset of knockdowns with an edge into it."""
    e = edges(cond).group_by("trans_ensg").agg(pl.col("cis_ensg"))
    return {t: frozenset(c) for t, c in e.iter_rows()}


def regulator_set(anchor_set, cond, removed=frozenset()):
    """make_gene_sets_coloc.py regulators_H4 on the graph with ``removed``
    knockdowns' rows dropped."""
    r = regulators_of(cond)
    out = set()
    for a in anchor_set:
        out |= r.get(a, frozenset())
    return out - set(removed)


@lru_cache
def anchors():
    c = load_coloc().filter(pl.col("H4") > H4)
    return {s: frozenset(g["Gene_id"]) for (s,), g in c.group_by("imd")}


def studies():
    d = load_diseases()
    return [s for s in d.index if s in anchors()]


def hubs_with_edges(pct, cond):
    return hub_lists()[pct][cond] & set(knockdowns(cond))


def removals(pct, cond):
    """('hub', 0, set) and ('random', i, set) for i < N_RANDOM. Random draws
    remove as many knockdowns as there are hubs with >= 1 edge, uniformly from
    the knockdowns with >= 1 edge; seed per (pct, condition, repeat)."""
    if pct == 0:
        yield "hub", 0, frozenset()
        for i in range(N_RANDOM):
            yield "random", i, frozenset()
        return
    hub = hubs_with_edges(pct, cond)
    yield "hub", 0, frozenset(hub)
    pool = np.array(knockdowns(cond))
    for i in range(N_RANDOM):
        rng = np.random.default_rng([SEED, pct, CONDS.index(cond), i])
        yield "random", i, frozenset(rng.choice(pool, len(hub), replace=False))
