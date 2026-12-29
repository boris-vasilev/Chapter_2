#!/usr/bin/env python
"""Supplementary: matching ablation for the pseudo-anchor null (gene-set level).

Three matching schemes, applied incrementally, for the 5 matched-null runs:

  1. Quantile bins   plain quantile bins on out-degree (4), in-degree (4) and
                     expression (5); exact stratum, else nearest stratum.
  2. + zero bin      as 1, but in- and out-degree get a separate zero bin plus
                     4 quantile bins among non-zero genes (matching.Binning).
  3. + k-NN          as 2, but knocked-down anchors (out-degree > 0) are matched
                     by nearest neighbour on out-degree (matching.Matcher: the
                     method used in the pipeline).

Schemes 1-2 are defined here; scheme 3 is imported from
nf_ldsc_permutation/bin/matching.py. All schemes share the pools, the
unmeasured-anchor rule and the per-draw seeds (perm_rng(42, perm, cond)).
Scheme-3 draws are checked against the pipeline's pseudo-anchor sets.

  uv run python vis/permutation/matching_ablation/matching_ablation.py   (from repo root)

Outputs (this folder): draws.csv, balance_summary.csv, scheme3_check.csv,
fig_s_matching_ablation.{pdf,png}.
"""

from __future__ import annotations

import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import polars as pl

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "nf_ldsc_permutation/bin"))
sys.path.insert(0, str(HERE.parent))

from matching import (  # noqa: E402
    Binning, _bin_quantile, build_matcher, convergent_regulators,
    convergent_targets, load_coloc_genes, perm_rng,
)
from pcommon import (  # noqa: E402
    COND_NAMES, DISEASE_NAMES, FIG_WIDTH, STUDY_SHORT, plain_log_axis, setup_style,
)

import matplotlib.pyplot as plt  # noqa: E402  (pcommon sets the Agg backend)
from matplotlib.lines import Line2D  # noqa: E402

VARIANT = "deg0_cells50_ot1_p0.05_z2.0_lfc0.5_h40.8_k1-1_w10000_snp1000"
DE = ROOT / f"results/ldsc/{VARIANT}/DE_results.csv"
PERM = ROOT / f"results/ldsc_permutation/{VARIANT}_bins4-5_knn20_seed42"
EXPR = ROOT / "data/screen_expression.tsv"
COLOC = ROOT / "data/coloc_dat.tsv"
STUDY_INFO = ROOT / "data/GWAS_study_info.csv"
# As the pipeline: gene_coord = unmeasured pool, protein-coding = coding flag.
COORD = {"GRCh37": ("data/gene_coord.txt", "data/gene_coord_protein_coding.txt"),
         "GRCh38": ("data/gene_coord_hg38.txt", "data/gene_coord_protein_coding_hg38.txt")}
RUNS = [("AITD_Saevarsdottir_32581359_1", "Rest"),
        ("AITD_Saevarsdottir_32581359_1", "Stim8hr"),
        ("AITD_Saevarsdottir_32581359_1", "Stim48hr"),
        ("ASTCO_Ferreira_30929738_1", "Rest"),
        ("ASTCO_Ferreira_30929738_1", "Stim48hr")]
N_PERM, SEED, MIN_LFC = 200, 42, 0.5

SCHEMES = ["quantile", "zero_bin", "knn"]
SCHEME_LABELS = {"quantile": "1  Quantile bins (in, out, expression)",
                 "zero_bin": "2  + zero bin for in- and out-degree",
                 "knn": "3  + k-NN on out-degree (method used)"}
SCHEME_COLOURS = {"quantile": "#E69F00", "zero_bin": "#56B4E9", "knn": "#0072B2"}
METRICS = {  # column -> (panel title, log axis)
    "n_knocked_down": ("Knocked-down anchors", False),
    "total_out_degree": ("Summed out-degree", True),
    "median_in_degree": ("Median in-degree", False),
    "median_expression": ("Median expression", False),
    "n_regulators": ("Regulators", False),
    "n_targets": ("Targets", True),
}


# --- schemes 1 and 2 --------------------------------------------------------

class QuantileBinning(Binning):
    """Scheme 1: plain quantile bins for all three variables (no zero bin)."""

    def __init__(self, pool, out_deg, in_deg, expr, n_degree_bins=4, n_expr_bins=5):
        super().__init__(pool, out_deg, in_deg, expr, n_degree_bins, n_expr_bins)
        q = np.linspace(0, 1, n_degree_bins + 1)
        self.out_edges = np.quantile([out_deg.get(g, 0) for g in pool], q)
        self.in_edges = np.quantile([in_deg.get(g, 0) for g in pool], q)

    def key(self, g):
        o, i, e = self.values(g)
        return (_bin_quantile(o, self.out_edges, self.n_degree_bins),
                _bin_quantile(i, self.in_edges, self.n_degree_bins),
                _bin_quantile(e, self.expr_edges, self.n_expr_bins))


def stratum_sample(matcher, binning, anchors, rng):
    """One pseudo-anchor per anchor from its exact stratum (nearest non-empty
    stratum by L1 bin distance if exhausted). Unmeasured anchors as in
    Matcher.sample. Returns (pseudo set, number of fallbacks)."""
    strata = defaultdict(list)
    for g in matcher.measured_pool:
        strata[binning.key(g)].append(g)
    drawn, n_fallback = set(), 0
    for g in sorted(anchors):
        if not matcher.is_measured(g):
            cands = [x for x in matcher.unmeasured_pool[g in matcher.protein_coding]
                     if x not in drawn]
        else:
            k = binning.key(g)
            cands = [x for x in strata.get(k, []) if x not in drawn]
            if not cands:
                n_fallback += 1
                dist = {sk: sum(abs(a - b) for a, b in zip(sk, k)) for sk, genes in strata.items()
                        if any(x not in drawn for x in genes)}
                best = min(dist.values())
                cands = sorted(x for sk, d in dist.items() if d == best
                               for x in strata[sk] if x not in drawn)
        drawn.add(cands[int(rng.integers(len(cands)))])
    return drawn, n_fallback


# --- balance metrics --------------------------------------------------------

def metrics(anchors, matcher, edges):
    b = matcher.binning
    meas = [g for g in anchors if matcher.is_measured(g)]
    out = [b.out_deg.get(g, 0) for g in anchors]
    return {
        "n_anchors": len(anchors),
        "n_measured": len(meas),
        "n_knocked_down": sum(o > 0 for o in out),
        "total_out_degree": sum(out),
        "median_in_degree": float(np.median([b.in_deg.get(g, 0) for g in meas])),
        "median_expression": float(np.median([matcher.expr[g] for g in meas])),
        "n_regulators": len(convergent_regulators(edges, anchors)),
        "n_targets": len(convergent_targets(edges, anchors)),
    }


def read_set(path):
    return {l.strip() for l in path.read_text().splitlines() if l.strip()}


def run_all():
    de = pl.read_csv(DE, columns=["cis_ensg", "trans_ensg", "culture_condition", "logFC"])
    build = dict(pl.read_csv(STUDY_INFO).select("study", "build").iter_rows())
    all_coloc = load_coloc_genes(str(COLOC), "CD4", 0.8)
    rows, checks = [], []
    for study, cond in RUNS:
        coord, pc = COORD[build[study]]
        m, edges = build_matcher(de, cond, MIN_LFC, str(EXPR), all_coloc,
                                 str(ROOT / coord), str(ROOT / pc))
        qbin = QuantileBinning(m.measured_pool, m.binning.out_deg, m.binning.in_deg, m.expr)
        real = load_coloc_genes(str(COLOC), "CD4", 0.8, study)
        base = {"study": study, "trait": STUDY_SHORT[study], "condition": cond}
        rows.append(base | {"scheme": "real", "perm": 0, "n_fallback": 0}
                    | metrics(real, m, edges))
        for p in range(1, N_PERM + 1):
            for scheme in SCHEMES:
                rng = perm_rng(SEED, p, cond)
                if scheme == "knn":
                    pseudo, log = m.sample(real, rng)
                    n_fb = log["n_fallback"]
                else:
                    pseudo, n_fb = stratum_sample(
                        m, qbin if scheme == "quantile" else m.binning, real, rng)
                met = metrics(pseudo, m, edges)
                rows.append(base | {"scheme": scheme, "perm": p, "n_fallback": n_fb} | met)
                if scheme == "knn":
                    gs = PERM / study / f"perm{p}" / "gene_sets"
                    ref = {a: read_set(gs / f"{study}_{cond}_{a}.txt")
                           for a in ("H4_genes", "regulators_H4", "targets_H4")}
                    checks.append(base | {
                        "perm": p,
                        "anchors_identical": ref["H4_genes"] == pseudo,
                        "n_regulators_identical": len(ref["regulators_H4"]) == met["n_regulators"],
                        "n_targets_identical": len(ref["targets_H4"]) == met["n_targets"]})
        print(f"{study} {cond}: done", file=sys.stderr)
    return pl.DataFrame(rows), pl.DataFrame(checks)


def summarise(draws):
    real = draws.filter(pl.col("scheme") == "real")
    null = draws.filter(pl.col("scheme") != "real")
    out = []
    for (study, cond, scheme), g in null.group_by(["study", "condition", "scheme"]):
        r = real.filter((pl.col("study") == study) & (pl.col("condition") == cond)).row(0, named=True)
        for met in METRICS:
            x = g[met].to_numpy().astype(float)
            out.append({"trait": STUDY_SHORT[study], "condition": cond, "scheme": scheme,
                        "metric": met, "real": r[met], "null_median": np.median(x),
                        "null_q025": np.quantile(x, 0.025), "null_q975": np.quantile(x, 0.975),
                        "frac_draws_equal_real": float(np.mean(x == r[met])),
                        "real_inside_95": bool(np.quantile(x, 0.025) <= r[met] <= np.quantile(x, 0.975)),
                        "n_perm_with_fallback": int((g["n_fallback"] > 0).sum())})
    order = {s: i for i, s in enumerate(SCHEMES)}
    return (pl.DataFrame(out)
            .with_columns(pl.col("scheme").replace_strict(order).alias("_o"))
            .sort("trait", "condition", "metric", "_o").drop("_o"))


# --- figure -----------------------------------------------------------------

def plot(draws):
    setup_style()
    fig, axes = plt.subplots(len(RUNS), len(METRICS), figsize=(FIG_WIDTH, 7.4))
    for i, (study, cond) in enumerate(RUNS):
        sub = draws.filter((pl.col("study") == study) & (pl.col("condition") == cond))
        real = sub.filter(pl.col("scheme") == "real")
        for j, (met, (title, log)) in enumerate(METRICS.items()):
            ax = axes[i][j]
            for x, s in enumerate(SCHEMES):
                v = sub.filter(pl.col("scheme") == s)[met].to_numpy().astype(float)
                lo, q1, med, q3, hi = np.quantile(v, [0.025, 0.25, 0.5, 0.75, 0.975])
                c = SCHEME_COLOURS[s]
                ax.vlines(x, lo, hi, color=c, lw=0.8)
                ax.vlines(x, q1, q3, color=c, lw=3)
                ax.plot(x, med, "o", ms=3.5, mfc="white", mec=c, mew=0.9, zorder=3)
            r = real[met].item()
            ax.axhline(r, color="k", lw=0.8, ls="--", zorder=0)
            if log:
                plain_log_axis(ax, "y")
            ax.set_xlim(-0.6, 2.6)
            ax.set_xticks(range(3))
            ax.set_xticklabels(["1", "2", "3"] if i == len(RUNS) - 1 else [], fontsize=6)
            ax.tick_params(axis="y", labelsize=6)
            if i == 0:
                ax.set_title(title, fontsize=7)
        name = DISEASE_NAMES[STUDY_SHORT[study]].replace(" (", "\n(").replace(
            "thyroid disease", "thyroid\ndisease")
        axes[i][0].set_ylabel(f"{name}, {COND_NAMES[cond]}", fontsize=6.5)
    fig.supxlabel("Matching scheme", fontsize=7, y=0.005)
    fig.tight_layout(w_pad=0.6, h_pad=0.8, rect=(0, 0.02, 1, 1))
    handles = [Line2D([], [], color=SCHEME_COLOURS[s], lw=3, label=SCHEME_LABELS[s])
               for s in SCHEMES]
    handles.append(Line2D([], [], color="k", lw=0.8, ls="--", label="Real anchors"))
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=2,
               frameon=False, fontsize=6.5, title="Dot: median of 200 draws; thick bar: "
               "25–75%; thin bar: 2.5–97.5%", title_fontsize=6)
    for ext in ("pdf", "png"):
        fig.savefig(HERE / f"fig_s_matching_ablation.{ext}", bbox_inches="tight")


def main():
    draws, checks = run_all()
    draws.write_csv(HERE / "draws.csv")
    checks.write_csv(HERE / "scheme3_check.csv")
    summarise(draws).write_csv(HERE / "balance_summary.csv")
    print("scheme 3 identical to pipeline sets:",
          checks.select(pl.exclude("study", "trait", "condition", "perm").all()).row(0),
          file=sys.stderr)
    plot(draws)


if __name__ == "__main__":
    main()
