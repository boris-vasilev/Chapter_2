# Chapter 2 outputs

Built by `cd vis && uv run 00_build_all.py`. Paths match Thesis/Chapter_1/figures/ch2/.

| File | Script | Content |
|---|---|---|
| `INDEX.md` | `vis/00_build_all.py` | This index. |
| `numbers_for_text.md` | `vis/numbers_for_text.py` | Numbers quoted in ch2.tex, by Results paragraph, with sources. |
| `main/table_2_1_traits.tex` | `vis/01_coloc_summary_table.py` | Table 2.1: traits. |
| `main/overview.pdf` | `vis/07_fig_2_1.py` | Study design, anchor coverage, anchor overlap. |
| `main/graph_and_sets.pdf` | `vis/05_perturbation_graph.py` | Graph degrees, SNP coverage, set sizes, largest-anchor share. |
| `main/regulator_overlap.pdf` | `vis/04_jaccard_heatmaps.py` | Regulator Jaccard per condition + observed vs matched pseudo-anchors. |
| `main/heritability/heritability_dot_plot.pdf` | `vis/heritability/02_fig_4_heritability.py` | S-LDSC enrichment and τ*. |
| `main/permutation/matched_null.pdf` | `vis/permutation/fig_5_matched_null.py` | Matched pseudo-anchor null and recovery. |
| `main/hub_exclusion/overlap.pdf` | `vis/hub_exclusion/fig_overlap.py` | Overlap, set size and recovery after hub removal. |
| `main/hub_exclusion/heritability.pdf` | `vis/hub_exclusion/fig_heritability.py` | Regulator τ* after hub removal. |
| `supp/set_size_by_condition.pdf` | `vis/03_condition_size_change.py` | Set sizes by condition. |
| `supp/target_overlap.pdf` | `vis/04_jaccard_heatmaps.py` | Target Jaccard per condition. |
| `supp/heritability/enrichment_vs_tau.pdf` | `vis/heritability/04_fig_s_scatter.py` | Enrichment vs τ*. |
| `supp/hub_exclusion/hub_annotation.pdf` | `vis/hub_exclusion/fig_hub_annotation.py` | Regulator τ* with hub annotations in the model. |
| `data/table_2_1_traits.csv` | `vis/01_coloc_summary_table.py` | Table 2.1 values. |
| `data/set_size_by_condition_tests.csv` | `vis/03_condition_size_change.py` | Friedman / Wilcoxon tests and fold changes. |
| `data/anchor_coverage.csv` | `vis/07_fig_2_1.py` | Anchor category per trait x condition. |
| `data/jaccard_anchors_observed.csv` | `vis/07_fig_2_1.py` | Anchor-set Jaccard matrix. |
| `data/jaccard_regulators_matched_null.csv` | `vis/04_jaccard_heatmaps.py` | Observed vs matched-null median Jaccard. |
| `data/degrees.csv` | `vis/05_perturbation_graph.py` | Out- and in-degree per gene x condition. |
| `data/set_sizes.csv` | `vis/05_perturbation_graph.py` | Set size per trait x condition x set. |
| `data/genome_coverage.csv` | `vis/05_perturbation_graph.py` | % of reference SNPs per set. |
| `data/largest_anchor_share.csv` | `vis/05_perturbation_graph.py` | Share of each set from its largest anchor. |
| `data/overview_numbers.csv` | `vis/05_perturbation_graph.py` | Per-condition graph and set-size summaries. |
| `data/heritability_long.csv` | `vis/heritability/01_collect_results.py` | S-LDSC per trait x condition x set, with FDR. |
| `data/ldsc_runs.csv` | `vis/heritability/01_collect_results.py` | S-LDSC run status. |
| `data/hub_exclusion/ov_checks.csv` | `vis/hub_exclusion/00_checks.py` | Hub-list and rebuild checks (A-D). |
| `data/hub_exclusion/ov_hub_lists.csv` | `vis/hub_exclusion/00_checks.py` | Hub lists per condition x quantile. |
| `data/hub_exclusion/ov_hub_cutoffs.csv` | `vis/hub_exclusion/00_checks.py` | Implied DEG-count cut-offs. |
| `data/hub_exclusion/ov_hub_crosscheck.csv` | `vis/hub_exclusion/00_checks.py` | Cross-check against the supplementary table. |
| `data/hub_exclusion/ov_pseudo_generation.csv` | `vis/hub_exclusion/01_pseudo_sets.py` | Pseudo-anchor set generation log. |
| `data/hub_exclusion/ov_pseudo_reference_check.csv` | `vis/hub_exclusion/01_pseudo_sets.py` | Pseudo sets vs the permutation run. |
| `data/hub_exclusion/ov_1a_pairs.csv` | `vis/hub_exclusion/02_overlap.py` | Pairwise Jaccard per removal. |
| `data/hub_exclusion/ov_1b_by_removal.csv` | `vis/hub_exclusion/02_overlap.py` | Median Jaccard per random repeat. |
| `data/hub_exclusion/ov_1b_summary.csv` | `vis/hub_exclusion/02_overlap.py` | Median Jaccard by pair class, hub vs random. |
| `data/hub_exclusion/ov_1c_by_removal.csv` | `vis/hub_exclusion/02_overlap.py` | Median set size per random repeat. |
| `data/hub_exclusion/ov_1c_summary.csv` | `vis/hub_exclusion/02_overlap.py` | Median set size, hub vs random. |
| `data/hub_exclusion/ov_2_trait.csv` | `vis/hub_exclusion/03_recovery.py` | Pseudo-anchor recovery per trait. |
| `data/hub_exclusion/ov_2_group.csv` | `vis/hub_exclusion/03_recovery.py` | Recovery median by group. |
| `data/hub_exclusion/ov_2_checks.csv` | `vis/hub_exclusion/03_recovery.py` | Recovery checks against the permutation run. |
| `data/hub_exclusion/heritability_long.csv` | `vis/hub_exclusion/04_collect_heritability.py` | S-LDSC for the hub-exclusion designs. |
| `data/hub_exclusion/h2b_summary.csv` | `vis/hub_exclusion/fig_heritability.py` | Median τ* and significant counts per removal. |
| `data/hub_exclusion/h2c_paired.csv` | `vis/hub_exclusion/fig_heritability.py` | Per-trait mean τ*, all knockdowns vs removed. |
| `data/hub_exclusion/h3a_tau_star_by_model.csv` | `vis/hub_exclusion/fig_hub_annotation.py` | Per-trait mean τ* (and SE) per hub model. |
| `data/hub_exclusion/h3_regulator_status.csv` | `vis/hub_exclusion/fig_hub_annotation.py` | Fit status per trait x condition x model. |
| `data/jaccard_regulators_Rest_observed.csv` | `vis/04_jaccard_heatmaps.py` | Regulators Jaccard matrix, Rest. |
| `data/jaccard_regulators_Stim8hr_observed.csv` | `vis/04_jaccard_heatmaps.py` | Regulators Jaccard matrix, Stim8hr. |
| `data/jaccard_regulators_Stim48hr_observed.csv` | `vis/04_jaccard_heatmaps.py` | Regulators Jaccard matrix, Stim48hr. |
| `data/jaccard_targets_Rest_observed.csv` | `vis/04_jaccard_heatmaps.py` | Targets Jaccard matrix, Rest. |
| `data/jaccard_targets_Stim8hr_observed.csv` | `vis/04_jaccard_heatmaps.py` | Targets Jaccard matrix, Stim8hr. |
| `data/jaccard_targets_Stim48hr_observed.csv` | `vis/04_jaccard_heatmaps.py` | Targets Jaccard matrix, Stim48hr. |
