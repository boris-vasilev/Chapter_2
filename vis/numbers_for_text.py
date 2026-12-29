#!/usr/bin/env python
"""Numbers quoted in the Chapter 2 text (Thesis/Chapter_1/ch2.tex), in the
order of its Results paragraphs, each with the data file it comes from.

Reads only figures/ch2/data/ (written by the other scripts) plus, for the
permutation paragraph, the permutation results via permutation/pcommon.py.
Writes figures/ch2/numbers_for_text.md. Reports values; does not check them
against the text.

  uv run numbers_for_text.py
"""

import importlib
import sys

import numpy as np
import pandas as pd

from common import CONDS, COND_SHORT, DATA_OUT, HERE, OUT, load_diseases

sys.path.insert(0, str(HERE / "permutation"))
import pcommon  # noqa: E402

pair_class = importlib.import_module("04_jaccard_heatmaps").pair_class

HX = DATA_OUT / "hub_exclusion"
EXPANDED = ["regulators_H4", "targets_H4"]
SET = {"H4_genes": "anchors", "regulators_H4": "regulators", "targets_H4": "targets"}


def read(name):
    return pd.read_csv(DATA_OUT / name)


def by_cond(values, fmt="{:.2f}"):
    """'a / b / c' over Rest, 8 h, 48 h."""
    return " / ".join(fmt.format(values[c]) for c in CONDS)


def rng(values, fmt="{:.2f}"):
    lo, hi = min(values), max(values)
    return fmt.format(lo) if fmt.format(lo) == fmt.format(hi) else \
        f"{fmt.format(lo)}–{fmt.format(hi)}"


def src(*files):
    return "_Source: " + ", ".join(f"`{f}`" for f in files) + "_"


def bh(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[o] = np.minimum(q, 1)
    return out


# ---- sections ----------------------------------------------------------------

def anchors(dis):
    t = read("table_2_1_traits.csv")
    cov = read("anchor_coverage.csv")
    per_cond = cov.groupby("condition").size()
    J = read("jaccard_anchors_observed.csv").set_index("Unnamed: 0")
    study_of = dict(zip(dis.display_name, dis.index))
    pairs = []
    for i, a in enumerate(J.index):
        for b in J.columns[i + 1:]:
            pairs.append((J.loc[a, b], a, b,
                          pair_class(dis, study_of[a], study_of[b]) or "same GWAS"))
    pairs.sort(reverse=True)
    cross = max(v for v, *_, c in pairs if c == "IMD–control")
    L = ["## Anchors (Table 2.1, Fig. 2.1)", "",
         f"- Traits: {(t.Class == 'IMD').sum()} IMDs, {(t.Class != 'IMD').sum()} controls; "
         f"CD4+ eQTL studies per trait: {rng(t['CD4+ eQTL studies'], '{:d}')}.",
         f"- Anchors per trait: {rng(t['Coloc genes (PP.H4 > 0.8)'], '{:d}')}.",
         f"- Anchors in total: {per_cond.iloc[0]} (trait x anchor), "
         f"{cov.anchor.nunique()} unique genes.",
         "- Anchor-set Jaccard, highest pairs: " + "; ".join(
             f"{a} – {b} {v:.3f}" for v, a, b, _ in pairs[:4]) + ".",
         f"- Largest IMD–control anchor Jaccard: {cross:.3f}.",
         src("data/table_2_1_traits.csv", "data/anchor_coverage.csv",
             "data/jaccard_anchors_observed.csv"), ""]
    return L


def expansion():
    ov = read("overview_numbers.csv").set_index("condition")
    cov = read("anchor_coverage.csv")
    n = cov.groupby(["condition", "category"]).size().unstack(fill_value=0)
    tot = n.sum(axis=1)
    reg = n["both"] + n.get("regulators only", 0)
    tgt = n["both"] + n.get("targets only", 0)
    nei = n["neither"]
    sizes = read("set_sizes.csv")
    t = sizes[sizes.annot == "targets_H4"]
    empty = t[t.n_genes == 0]
    pct = lambda s: by_cond((100 * s / tot).to_dict(), "{:.0f}")  # noqa: E731
    L = ["## Which anchors enter the expansion (Fig. 2.1B)", "",
         f"- Effective knockdowns changing ≥ 1 other gene (regulator universe), "
         f"Rest / 8 h / 48 h: {by_cond(ov.regulator_universe, '{:,}')}.",
         f"- Anchors contributing regulators: {by_cond(reg, '{:d}')} "
         f"({pct(reg)} %).",
         f"- Anchors contributing targets (effective knockdowns): {by_cond(tgt, '{:d}')} "
         f"({pct(tgt)} %).",
         f"- Anchors contributing neither: {by_cond(nei, '{:d}')} ({pct(nei)} %).",
         f"- Empty target sets ({len(empty)}): " + "; ".join(
             f"{r.disease} {COND_SHORT[r.condition]}" for r in empty.itertuples()) + ".",
         src("data/overview_numbers.csv", "data/anchor_coverage.csv",
             "data/set_sizes.csv"), ""]
    return L


def graph():
    ov = read("overview_numbers.csv").set_index("condition")
    deg = read("degrees.csv")
    out = (deg[deg.direction == "out"]
           .sort_values(["degree", "gene"], ascending=[False, True], kind="stable")
           .drop_duplicates("gene").head(5))
    L = ["## Structure of the perturbation-response graph (Fig. 2.2A–B)", "",
         f"- Out-degree median: {by_cond(ov.out_degree_median, '{:.0f}')}; "
         f"99th percentile: {by_cond(ov.out_degree_p99, '{:.0f}')}; "
         f"max: {by_cond(ov.out_degree_max, '{:d}')}.",
         "- Largest out-degree knockdowns: " + ", ".join(
             f"{r.gene} ({r.degree}, {COND_SHORT[r.culture_condition]})"
             for r in out.itertuples()) + ".",
         f"- In-degree median: {by_cond(ov.in_degree_median, '{:.0f}')}; "
         f"max: {by_cond(ov.in_degree_max, '{:d}')}.",
         src("data/overview_numbers.csv", "data/degrees.csv"), ""]
    return L


def set_sizes():
    ov = read("overview_numbers.csv").set_index("condition")
    tests = read("set_size_by_condition_tests.csv").set_index("annot")
    L = ["## Size of expanded sets (Fig. 2.2C–D, set_size_by_condition)", "",
         f"- Median regulator set, % of the regulator universe: "
         f"{by_cond(ov.regulator_set_pct_universe_median, '{:.1f}')}; largest: "
         f"{ov.regulator_set_pct_universe_max.max():.1f} %.",
         "- Median fold change vs Rest (2^median log2 FC over traits):"]
    for a in EXPANDED:
        r = tests.loc[a]
        L.append(f"  - {SET[a]} (n = {r.n_diseases}): 8 h "
                 f"{2 ** r.median_log2fc_Stim8hr:.2f}× (Wilcoxon p = "
                 f"{r.wilcoxon_Stim8hr_vs_Rest_p:.2g}), 48 h {2 ** r.median_log2fc_Stim48hr:.2f}× "
                 f"(p = {r.wilcoxon_Stim48hr_vs_Rest_p:.2g}); Friedman p = {r.friedman_p:.2g}.")
    L += [f"- Median % of reference SNPs covered (±10 kb), Rest / 8 h / 48 h: "
          f"anchors {by_cond(ov.pct_snps_median_anchors)}, regulators "
          f"{by_cond(ov.pct_snps_median_regulators)}, targets "
          f"{by_cond(ov.pct_snps_median_targets)}.",
          src("data/overview_numbers.csv", "data/set_size_by_condition_tests.csv"), ""]
    return L


def overlap_values(dis, set_name, cond):
    m = read(f"jaccard_{set_name}_{cond}_observed.csv").set_index("Unnamed: 0")
    study_of = dict(zip(dis.display_name, dis.index))
    rows = []
    for i, a in enumerate(m.index):
        for b in m.columns[i + 1:]:
            rows.append({"a": a, "b": b, "j": m.loc[a, b],
                         "cls": pair_class(dis, study_of[a], study_of[b]) or "same GWAS",
                         "imd": (dis.loc[study_of[a], "group"] == "IMD")
                         and (dis.loc[study_of[b], "group"] == "IMD")})
    return pd.DataFrame(rows)


def concentration(dis):
    sh = read("largest_anchor_share.csv")
    med = sh.groupby(["annot", "condition"]).top_share.median() * 100
    L = ["## Target sets are concentrated, regulator sets distributed "
         "(Fig. 2.2E, target_overlap, regulator_overlap)", "",
         "- Share of the set from its largest anchor, median over traits, "
         "Rest / 8 h / 48 h: targets "
         f"{by_cond(med['targets_H4'], '{:.0f}')} %, regulators "
         f"{by_cond(med['regulators_H4'], '{:.0f}')} %.",
         "- Jaccard by condition (Rest / 8 h / 48 h). IMD–IMD excludes the 5 "
         "same-GWAS pairs (61 pairs); 'all IMD pairs' includes them (66 pairs):"]
    for s in ("targets", "regulators"):
        d = {c: overlap_values(dis, s, c) for c in CONDS}
        ii = {c: d[c][d[c].cls == "IMD–IMD"] for c in CONDS}
        ai = {c: d[c][d[c].imd] for c in CONDS}
        L.append(f"  - {s}, IMD–IMD median: {by_cond({c: ii[c].j.median() for c in CONDS}, '{:.3f}')}; "
                 f"% > 0.2: {by_cond({c: 100 * (ii[c].j > 0.2).mean() for c in CONDS}, '{:.0f}')} "
                 f"(all IMD pairs: {by_cond({c: 100 * (ai[c].j > 0.2).mean() for c in CONDS}, '{:.0f}')}).")
        if s == "targets":
            allp = pd.concat([d[c].assign(cond=c) for c in CONDS])
            top = allp[allp.j > 0.5].sort_values("j", ascending=False)
            L.append(f"  - targets, pairs with Jaccard > 0.5 (max {allp.j.max():.2f}): " +
                     "; ".join(f"{r.a} – {r.b} {COND_SHORT[r.cond]} {r.j:.2f}"
                               for r in top.itertuples()) + ".")
    shared = (sh[sh.annot == "targets_H4"].groupby(["condition", "top_anchor"]).study
              .apply(lambda x: sorted(dis.loc[x, "display_name"])).loc[lambda x: x.str.len() > 1])
    L.append("- Target sets sharing a dominant anchor: " + "; ".join(
        f"{a} ({COND_SHORT[c]}): {', '.join(v)}" for (c, a), v in shared.items()) + ".")
    nl = read("jaccard_regulators_matched_null.csv")
    L += ["- Regulator Jaccard vs matched pseudo-anchors (median over pairs; null = "
          "200 draws, draw k of one trait against draw k+1 of the other):", "",
          "| Pairs | Condition | Observed | Null median | Null 95 % | Draws ≥ observed |",
          "|---|---|---|---|---|---|"]
    for r in nl.itertuples():
        L.append(f"| {r.pair_class} ({r.n_pairs}) | {COND_SHORT[r.condition]} | "
                 f"{r.observed_median:.3f} | {r.null_median:.3f} | "
                 f"{r.null_q025:.3f}–{r.null_q975:.3f} | {r.frac_draws_ge_observed:.3f} |")
    L += ["", src("data/largest_anchor_share.csv", "data/jaccard_*_observed.csv",
                  "data/jaccard_regulators_matched_null.csv"), ""]
    return L


def heritability():
    h = read("heritability_long.csv")
    fit = h[h.status == "fitted"]
    exp = fit[fit.annot.isin(EXPANDED)]
    imd, ctl = exp[exp.group == "IMD"], exp[exp.group != "IMD"]
    L = ["## Heritability enrichment (Fig. 4 dot plot, enrichment_vs_tau)", "",
         "Fitted sets only; significant = BH FDR < 0.05 within the expanded "
         "sets (regulators + targets).", "",
         f"- Expanded sets enriched: IMD {imd.enrichment_sig.sum()}/{len(imd)}, "
         f"control {ctl.enrichment_sig.sum()}/{len(ctl)}."]
    for a in EXPANDED:
        d = imd[imd.annot == a]
        n_tr = d.study.nunique()
        L.append(f"- IMD {SET[a]} enriched, Rest / 8 h / 48 h: " + by_cond(
            d.groupby("condition").enrichment_sig.sum(), "{:d}") +
            f" of {n_tr} traits with a fitted set; median enrichment IMD "
            f"{d.enrichment.median():.1f}, control "
            f"{ctl[ctl.annot == a].enrichment.median():.1f} (all conditions pooled).")
    sig = exp[exp.tau_star_sig.astype(bool)]
    L += ["- τ* significant (one-sided, FDR < 0.05): " + "; ".join(
              f"{r.disease} {SET[r.annot]} {COND_SHORT[r.condition]} "
              f"(τ* = {r.tau_star:.2f}, FDR = {r.tau_star_fdr:.3f})"
              for r in sig.itertuples()) + ".",
          f"- IMD expanded sets with nominal one-sided τ* p < 0.05: "
          f"{(imd.tau_star_p < 0.05).sum()}/{len(imd)}.",
          "- Not fitted: " + "; ".join(
              f"{s} {n}" for s, n in h[h.status != 'fitted'].status.value_counts().items()) + ".",
          src("data/heritability_long.csv"), ""]
    return L


def permutation():
    st = pcommon.run_stats().to_pandas()
    summ = pd.read_csv(pcommon.PERM_DIR / "summary_all.csv")
    anc = st[(st.set == "anchors") & (st.statistic == "enrichment")]
    exp = st[st.set != "anchors"].copy()
    exp["q"] = exp.groupby("statistic").empirical_p.transform(bh)
    low = exp[exp.empirical_p <= 0.05].sort_values("empirical_p")
    rec = pcommon.recovery("Rest").to_pandas().groupby("study")[
        ["reg_overlap_frac_of_real", "tgt_overlap_frac_of_real"]].median() * 100
    an = summ[summ.set == "anchors"]
    L = ["## Matched pseudo-anchor permutation (matched_null)", "",
         f"- Runs: {len(pcommon.RUNS)} trait x condition; null draws per run: "
         f"{rng(st.n_null, '{:d}')}.",
         f"- Anchor enrichment: real {rng(anc.real, '{:.0f}')}; null mean "
         f"{rng(an.null_enrichment_mean, '{:.1f}')}; empirical p "
         f"{rng(anc.empirical_p, '{:.3f}')}.",
         f"- Expanded comparisons (run x set x statistic): {(exp.empirical_p > 0.05).sum()}"
         f"/{len(exp)} with p > 0.05; median p {exp.empirical_p.median():.2f}.",
         "- p ≤ 0.05: " + "; ".join(
             f"{r.trait} {COND_SHORT[r.condition]} {r.set} {r.statistic} p = {r.empirical_p:.3f} "
             f"(BH q = {r.q:.4f})" for r in low.itertuples()) + ".",
         "  (BH within each statistic across the "
         f"{exp.groupby('statistic').size().iloc[0]} expanded sets.)",
         "- Recovery of the real set by pseudo-anchor expansions at Rest, median over draws: " +
         "; ".join(f"{s} regulators {r.reg_overlap_frac_of_real:.1f} %, targets "
                   f"{r.tgt_overlap_frac_of_real:.1f} %" for s, r in rec.iterrows()) + ".",
         src(f"results/ldsc_permutation/{pcommon.PERM_DIR.name}/ (per-permutation results, "
             "summary_all.csv, gene_sets)"), ""]
    return L


def hub_overlap():
    b = pd.read_csv(HX / "ov_1b_summary.csv")
    c = pd.read_csv(HX / "ov_1c_summary.csv")
    g = pd.read_csv(HX / "ov_2_group.csv")
    L = ["## Hub knockdowns drive the overlap (hub_exclusion/overlap)", "",
         "Ranges over the three conditions; random = median of 50 random removals.", "",
         "| Quantity | 0 % | 10 % hubs | 10 % random |", "|---|---|---|---|"]

    def row(label, d, fmt="{:.2f}"):
        z, t = d[d.pct_removed == 0], d[d.pct_removed == 10]
        L.append(f"| {label} | {rng(z.hub, fmt)} | {rng(t.hub, fmt)} | "
                 f"{rng(t.random_median, fmt)} |")

    for cls in ("IMD–IMD", "IMD–control", "control–control"):
        row(f"Median regulator Jaccard, {cls}", b[b.pair_class == cls])
    row("Median regulator set, % of knockdowns with an effect", c, "{:.1f}")
    for grp in ("IMD", "control"):
        d = g[g.group == grp].copy()
        d[["hub", "random_median"]] *= 100
        row(f"Recovery by pseudo-anchors, {grp}, median %", d, "{:.1f}")
    L += ["", src("data/hub_exclusion/ov_1b_summary.csv", "ov_1c_summary.csv",
                  "ov_2_group.csv"), ""]
    return L


def hub_heritability():
    s = pd.read_csv(HX / "h2b_summary.csv")
    s = s[s.condition == "all"].set_index(["group", "pct_excluded"])
    p = pd.read_csv(HX / "h2c_paired.csv")
    p10 = p[(p.pct_excluded == 10) & (p.group == "IMD")]
    pcts = sorted(s.index.get_level_values(1).unique())
    L = ["## Heritability of regulator sets is carried by hubs (hub_exclusion/heritability)", "",
         "Pooled over conditions.", "",
         "| Hubs removed | " + " | ".join(f"{x} %" for x in pcts) + " |",
         "|---|" + "---|" * len(pcts)]
    for grp in ("IMD", "non-IMD"):
        L.append(f"| Median τ*, {grp} | " +
                 " | ".join(f"{s.loc[(grp, x), 'median_tau_star']:.3f}" for x in pcts) + " |")
        L.append(f"| Enriched (FDR < 0.05), {grp} | " +
                 " | ".join(f"{s.loc[(grp, x), 'n_sig_enrichment']}/{s.loc[(grp, x), 'n_fitted']}"
                            for x in pcts) + " |")
    L += ["", f"- IMDs with lower mean τ* at 10 % removed than with all knockdowns: "
          f"{(p10.mean_tau_star < p10.mean_tau_star_deg0).sum()}/{len(p10)}.",
          src("data/hub_exclusion/h2b_summary.csv", "h2c_paired.csv"), ""]
    return L


def hub_annotation():
    a = pd.read_csv(HX / "h3a_tau_star_by_model.csv")
    w = a.pivot_table(index=["study", "group"], columns="model",
                      values=["mean_tau_star", "mean_tau_star_se"]).reset_index()
    t, se = w["mean_tau_star"], w["mean_tau_star_se"]
    imd = (w.group == "IMD").values
    L = ["## Conditioning on hubs (supp hub_exclusion/hub_annotation)", "",
         "Per-trait regulator τ* averaged over conditions; medians over traits.", ""]
    for g, m in (("IMD", imd), ("control", ~imd)):
        L.append(f"- {g} (n = {m.sum()}): baseline {t.baseline[m].median():.3f}, "
                 f"+ hubs {t.single[m].median():.3f}, + nested hubs {t.nested[m].median():.3f}.")
    L += [f"- IMDs lower with + hubs than baseline: "
          f"{(t.single[imd] < t.baseline[imd]).sum()}/{imd.sum()}; with nested hubs: "
          f"{(t.nested[imd] < t.baseline[imd]).sum()}/{imd.sum()}.",
          f"- Median SE of τ*, all traits: baseline {se.baseline.median():.3f}, + hubs "
          f"{se.single.median():.3f}, nested {se.nested.median():.3f}.",
          src("data/hub_exclusion/h3a_tau_star_by_model.csv"), ""]
    return L


def main():
    dis = load_diseases()
    L = ["# Numbers for the text — Chapter 2", "",
         "Generated by `vis/numbers_for_text.py`; sections follow the Results of ch2.tex.", ""]
    for part in (anchors(dis), expansion(), graph(), set_sizes(), concentration(dis),
                 heritability(), permutation(), hub_overlap(), hub_heritability(),
                 hub_annotation()):
        L += part
    out = OUT / "numbers_for_text.md"
    out.write_text("\n".join(L))
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
