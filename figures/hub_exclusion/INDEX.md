# Hub exclusion — index

Variants: **deg0_cells50_ot1_p0.05_z2.0_lfc0.5_h40.8_k1-1_w10000_snp1000 and hub0.99 / hub0.95 / hub0.90_deg0_cells50_ot1_p0.05_z2.0_lfc0.5_h40.8_k1-1_w10000_snp1000** (0, 1, 5, 10 % of regulators excluded per condition by out-degree). Rebuild with `uv run 00_build.py` in `vis/hub_exclusion/`.

| Figure | File | Message | Command (from vis/hub_exclusion) |
|---|---|---|---|
| Fig. H1 | `main/fig_h1_overlap.pdf` | Regulator-set overlap vs hub exclusion. IMD–IMD excess stays above both the size-only and the degree-aware expectation at every threshold; IMD–control and control–control fall to zero. A: Stim 8 h observed and size-only excess Jaccard per variant; B: median (IQR) size-only excess by pair class; E: same against the degree-aware expectation (filled = empirical FDR < 0.05); C: Spearman ρ with 0 %; D: median regulator-set size. | `uv run 02_fig_h1_overlap.py` |
| Fig. H1 | `main/fig_h1_overlap.png` | Regulator-set overlap vs hub exclusion. IMD–IMD excess stays above both the size-only and the degree-aware expectation at every threshold; IMD–control and control–control fall to zero. A: Stim 8 h observed and size-only excess Jaccard per variant; B: median (IQR) size-only excess by pair class; E: same against the degree-aware expectation (filled = empirical FDR < 0.05); C: Spearman ρ with 0 %; D: median regulator-set size. | `uv run 02_fig_h1_overlap.py` |
| Fig. H2 | `main/fig_h2_heritability.pdf` | IMD regulator-set enrichment and τ* fall with hub exclusion; control sets carried almost no signal at 0 %. No τ* change reaches FDR < 0.05 under the conservative test. A/C: Stim 8 h regulator estimates and change vs 0 %; B: IMD vs control summaries (pooled); D: enrichment SE and log2-enrichment CI width vs annotation size. | `uv run 04_fig_h2_heritability.py` |
| Fig. H2 | `main/fig_h2_heritability.png` | IMD regulator-set enrichment and τ* fall with hub exclusion; control sets carried almost no signal at 0 %. No τ* change reaches FDR < 0.05 under the conservative test. A/C: Stim 8 h regulator estimates and change vs 0 %; B: IMD vs control summaries (pooled); D: enrichment SE and log2-enrichment CI width vs annotation size. | `uv run 04_fig_h2_heritability.py` |
| Fig. S-H1 (regulators, Rest) | `supp/fig_s_h1_overlap_regulators_Rest.pdf` | As Fig. H1 A for regulators, Rest. Open circle on the diagonal = target set lost ≥ 1 seeding anchor as a hub. | `uv run 03_fig_s_overlap_heatmaps.py` |
| Fig. S-H1 (regulators, Rest) | `supp/fig_s_h1_overlap_regulators_Rest.png` | As Fig. H1 A for regulators, Rest. Open circle on the diagonal = target set lost ≥ 1 seeding anchor as a hub. | `uv run 03_fig_s_overlap_heatmaps.py` |
| Fig. S-H1 (regulators, Stim48hr) | `supp/fig_s_h1_overlap_regulators_Stim48hr.pdf` | As Fig. H1 A for regulators, Stim48hr. Open circle on the diagonal = target set lost ≥ 1 seeding anchor as a hub. | `uv run 03_fig_s_overlap_heatmaps.py` |
| Fig. S-H1 (regulators, Stim48hr) | `supp/fig_s_h1_overlap_regulators_Stim48hr.png` | As Fig. H1 A for regulators, Stim48hr. Open circle on the diagonal = target set lost ≥ 1 seeding anchor as a hub. | `uv run 03_fig_s_overlap_heatmaps.py` |
| Fig. S-H1 (targets, Rest) | `supp/fig_s_h1_overlap_targets_Rest.pdf` | As Fig. H1 A for targets, Rest. Open circle on the diagonal = target set lost ≥ 1 seeding anchor as a hub. | `uv run 03_fig_s_overlap_heatmaps.py` |
| Fig. S-H1 (targets, Rest) | `supp/fig_s_h1_overlap_targets_Rest.png` | As Fig. H1 A for targets, Rest. Open circle on the diagonal = target set lost ≥ 1 seeding anchor as a hub. | `uv run 03_fig_s_overlap_heatmaps.py` |
| Fig. S-H1 (targets, Stim8hr) | `supp/fig_s_h1_overlap_targets_Stim8hr.pdf` | As Fig. H1 A for targets, Stim8hr. Open circle on the diagonal = target set lost ≥ 1 seeding anchor as a hub. | `uv run 03_fig_s_overlap_heatmaps.py` |
| Fig. S-H1 (targets, Stim8hr) | `supp/fig_s_h1_overlap_targets_Stim8hr.png` | As Fig. H1 A for targets, Stim8hr. Open circle on the diagonal = target set lost ≥ 1 seeding anchor as a hub. | `uv run 03_fig_s_overlap_heatmaps.py` |
| Fig. S-H1 (targets, Stim48hr) | `supp/fig_s_h1_overlap_targets_Stim48hr.pdf` | As Fig. H1 A for targets, Stim48hr. Open circle on the diagonal = target set lost ≥ 1 seeding anchor as a hub. | `uv run 03_fig_s_overlap_heatmaps.py` |
| Fig. S-H1 (targets, Stim48hr) | `supp/fig_s_h1_overlap_targets_Stim48hr.png` | As Fig. H1 A for targets, Stim48hr. Open circle on the diagonal = target set lost ≥ 1 seeding anchor as a hub. | `uv run 03_fig_s_overlap_heatmaps.py` |
| Fig. S-H1 targets | `supp/fig_s_h1_targets_summary.pdf` | Target-set excess Jaccard by pair class (all sets; anchors unchanged) and Spearman ρ vs 0 %. Targets change only through anchor loss. | `uv run 03b_fig_s_h1_targets_summary.py` |
| Fig. S-H1 targets | `supp/fig_s_h1_targets_summary.png` | Target-set excess Jaccard by pair class (all sets; anchors unchanged) and Spearman ρ vs 0 %. Targets change only through anchor loss. | `uv run 03b_fig_s_h1_targets_summary.py` |
| Fig. S-H2 targets | `supp/fig_s_h2_targets_summary.pdf` | Target-set IMD vs control heritability summaries (all sets; anchors unchanged) and precision vs annotation size. | `uv run 06b_fig_s_h2_targets_summary.py` |
| Fig. S-H2 targets | `supp/fig_s_h2_targets_summary.png` | Target-set IMD vs control heritability summaries (all sets; anchors unchanged) and precision vs annotation size. | `uv run 06b_fig_s_h2_targets_summary.py` |
| Fig. S-H2 forest (Rest) | `supp/fig_s_h2_forest_Rest.pdf` | Log2 enrichment and τ* with 95 % CI for anchors, regulators and targets, Rest, per variant. Filled = FDR < 0.05; diamond = target set lost an anchor; grey = no estimate. | `uv run 05_fig_s_h2_forest.py` |
| Fig. S-H2 forest (Rest) | `supp/fig_s_h2_forest_Rest.png` | Log2 enrichment and τ* with 95 % CI for anchors, regulators and targets, Rest, per variant. Filled = FDR < 0.05; diamond = target set lost an anchor; grey = no estimate. | `uv run 05_fig_s_h2_forest.py` |
| Fig. S-H2 forest (Stim8hr) | `supp/fig_s_h2_forest_Stim8hr.pdf` | Log2 enrichment and τ* with 95 % CI for anchors, regulators and targets, Stim8hr, per variant. Filled = FDR < 0.05; diamond = target set lost an anchor; grey = no estimate. | `uv run 05_fig_s_h2_forest.py` |
| Fig. S-H2 forest (Stim8hr) | `supp/fig_s_h2_forest_Stim8hr.png` | Log2 enrichment and τ* with 95 % CI for anchors, regulators and targets, Stim8hr, per variant. Filled = FDR < 0.05; diamond = target set lost an anchor; grey = no estimate. | `uv run 05_fig_s_h2_forest.py` |
| Fig. S-H2 forest (Stim48hr) | `supp/fig_s_h2_forest_Stim48hr.pdf` | Log2 enrichment and τ* with 95 % CI for anchors, regulators and targets, Stim48hr, per variant. Filled = FDR < 0.05; diamond = target set lost an anchor; grey = no estimate. | `uv run 05_fig_s_h2_forest.py` |
| Fig. S-H2 forest (Stim48hr) | `supp/fig_s_h2_forest_Stim48hr.png` | Log2 enrichment and τ* with 95 % CI for anchors, regulators and targets, Stim48hr, per variant. Filled = FDR < 0.05; diamond = target set lost an anchor; grey = no estimate. | `uv run 05_fig_s_h2_forest.py` |
| Fig. S-H2 change (Rest) | `supp/fig_s_h2_delta_Rest.pdf` | Δ log2 enrichment and Δτ* vs 0 % for regulators and targets, Rest. CI conservative: ignores positive covariance between nested annotations. | `uv run 06_fig_s_h2_delta.py` |
| Fig. S-H2 change (Rest) | `supp/fig_s_h2_delta_Rest.png` | Δ log2 enrichment and Δτ* vs 0 % for regulators and targets, Rest. CI conservative: ignores positive covariance between nested annotations. | `uv run 06_fig_s_h2_delta.py` |
| Fig. S-H2 change (Stim8hr) | `supp/fig_s_h2_delta_Stim8hr.pdf` | Δ log2 enrichment and Δτ* vs 0 % for regulators and targets, Stim8hr. CI conservative: ignores positive covariance between nested annotations. | `uv run 06_fig_s_h2_delta.py` |
| Fig. S-H2 change (Stim8hr) | `supp/fig_s_h2_delta_Stim8hr.png` | Δ log2 enrichment and Δτ* vs 0 % for regulators and targets, Stim8hr. CI conservative: ignores positive covariance between nested annotations. | `uv run 06_fig_s_h2_delta.py` |
| Fig. S-H2 change (Stim48hr) | `supp/fig_s_h2_delta_Stim48hr.pdf` | Δ log2 enrichment and Δτ* vs 0 % for regulators and targets, Stim48hr. CI conservative: ignores positive covariance between nested annotations. | `uv run 06_fig_s_h2_delta.py` |
| Fig. S-H2 change (Stim48hr) | `supp/fig_s_h2_delta_Stim48hr.png` | Δ log2 enrichment and Δτ* vs 0 % for regulators and targets, Stim48hr. CI conservative: ignores positive covariance between nested annotations. | `uv run 06_fig_s_h2_delta.py` |
| Data | `data/hub_regulators.csv` | Hub regulators per threshold x condition (n_degs, anchor status). | `uv run 01_collect.py` |
| Data | `data/gene_set_rebuild.csv` | Check 1: every gene set rebuilt from the hub-filtered graph vs gene_sets/. | `uv run 01_collect.py` |
| Data | `data/set_sizes.csv` | Set sizes, universes, anchors lost, unchanged-anchor flag. | `uv run 01_collect.py` |
| Data | `data/jaccard_pairs.csv` | Pairwise observed / expected / excess Jaccard (Fig. H1 A, S-H1). | `uv run 01_collect.py` |
| Data | `data/heritability_long.csv` | S-LDSC estimates for all variants (01_collect_results parsers). | `uv run 01_collect.py` |
| Data | `data/anchor_shifts.csv` | Anchor estimates vs 0 % (tolerance check). | `uv run 01_collect.py` |
| Data | `data/top_shared_regulators.csv` | Top 20 regulators by number of IMD sets, per variant x condition. | `uv run 01_collect.py` |
| Data | `data/hub_anchor_fraction.csv` | Fraction of perturbed anchors that are hubs vs all perturbations. | `uv run 01_collect.py` |
| Data | `data/jaccard_degree_null_pairs.csv` | Pairwise degree-aware expected and excess Jaccard, regulators. | `uv run 01b_degree_null.py` |
| Data | `data/h1e_degree_null_summary.csv` | Fig. H1 E: degree-aware median excess, empirical p and FDR by pair class. | `uv run 01b_degree_null.py` |
| Data | `data/h1b_excess_summary.csv` | Fig. H1 B, S-H1 targets: median / IQR size-only excess Jaccard by pair class. | `uv run 02_fig_h1_overlap.py` |
| Data | `data/h1c_spearman.csv` | Fig. H1 C: Spearman ρ vs 0 %. | `uv run 02_fig_h1_overlap.py` |
| Data | `data/h1d_set_size.csv` | Fig. H1 D: median regulator-set size. | `uv run 02_fig_h1_overlap.py` |
| Data | `data/h2a_estimates.csv` | Fig. H2 A, S-H2 forest: estimates and FDR calls. | `uv run 04_fig_h2_heritability.py` |
| Data | `data/h2b_summary.csv` | Fig. H2 B: IMD vs control medians and significant counts. | `uv run 04_fig_h2_heritability.py` |
| Data | `data/h2c_delta.csv` | Fig. H2 C, S-H2 change: Δ vs 0 % with conservative z test. | `uv run 04_fig_h2_heritability.py` |
| Data | `data/h2d_precision.csv` | Fig. H2 D, S-H2 targets: enrichment SE and CI widths vs proportion of SNPs. | `uv run 04_fig_h2_heritability.py` |
| Text | `numbers_for_text.md` | Every number quoted in the text, with the closing statement on Q1 / Q2. | `uv run 07_numbers_for_text.py` |
| — | `INDEX.md` | This index. | `uv run 00_build.py` |
