# Chapter 2 update guide: 75-DEG design → no-DEG design (deg0)

`ch2.tex` is not in this repo. The only copy found is `/Users/borisvasilev/PhD/Thesis/Chapter_1/ch2.tex`, and every `ch2.tex:N` below refers to it. Paths are relative to `Chapter_2/` unless stated.

**How to read this guide**
- Plain statements are **read** from code or data, with `file:line` or `file → column`.
- **Computed** means I derived it in a scratch script from data in the repo (method stated; nothing saved in the repo).
- **Interpretation** marks my own reading; check it.

Designs:
- deg0 = `deg0_cells50_ot1_p0.05_z2.0_lfc0.5_h40.8_k1-1_w10000_snp1000`
- deg75 = same name with `deg75_`

---

## 0. Read this first: several deg0 figures are built from deg75 edges

> **Update (fixed since this guide was written; nothing committed):**
> - `load_edges` now reads `results/ldsc/<design>/DE_results.csv` (the pipeline's own table) and applies |logFC| ≥ 0.5 and no self-edges. `figures/deg0/` has been rebuilt, so `figures/deg0/data/` now holds the deg0 graph numbers and §3's REB values can be read from OV, `anchor_coverage.csv` and `largest_anchor_share.csv`.
> - All 162 deg0 gene sets match these edges (deg75: also 162 / 162).
> - The one difference from REB: Stim8hr has 4,645 knockdowns with ≥ 1 edge, not 4,644. The extra one is RHOH (ENSG00000168421, 2 edges, hits no anchor). The pipeline kept it; the local `DE_stats.suppl_table.csv` marks it `ontarget_significant = False`.
> - The `NOTES_*.md` copies and `figures/deg0_deg75_comparison/` are gone.
> - The numbers label now shows the design name, and the gene-rule drop is labelled "dropped (< 3 genes)".
> - `fig_s_deg_filter` panel C now uses the Fig. 5C recovery (see the note under §3).

**Read:**
- `vis/common.py:257-272` (`load_edges`) defaults to `data/DE_results_strong.csv`. That is the ≥ 75-DEG edge table (`vis/common.py:246-252`).
- Its callers never pass a deg0 table: `vis/05_perturbation_graph.py:301,307`, `vis/04_jaccard_heatmaps.py:297`, `vis/06_anchor_coverage.py:120`, `vis/07_fig_2_1.py:113`.
- No deg0 edge table exists locally. `results/ldsc/deg0…/` holds only `gene_sets/` and `ldsc_results/`.

**Evidence that this matters:**
- In `figures/deg0/data/overview_numbers.csv`, every degree and universe column (`regulator_universe`, `out_degree_*`, `in_degree_*`) is identical to `figures/deg75/data/overview_numbers.csv`.
- `figures/deg0/data/anchor_coverage.csv` gives the same counts as deg75.

**Affected deg0 outputs** (gene sets are deg0, edges are deg75):
- Fig. 2.1B: `anchor_coverage.csv`
- Fig. 2.2A and B: `degrees.csv`
- Fig. 2.2D: the dashed "all knockdowns" line
- Fig. 2.2E: `largest_anchor_share.csv`
- The "expected" Jaccard behind S2B, S2D and 2.6A
- `overview_numbers.csv` → `regulator_set_pct_universe_*`, which divides deg0 set sizes by the deg75 universe

**Not affected** (read deg0 gene sets or deg0 S-LDSC): set sizes, observed Jaccard, `genome_coverage.csv`, all of `data/heritability/`, all of `permutation/`.

**Computed** (deg0 graph numbers used in §3). I rebuilt the deg0 edges with:
- `permutation_analysis/scripts/overlap_nodeg.py:49-57` (`knockdown_edges`, min DEGs 0)
- `nf_ldsc_permutation/bin/matching.py:50-57` (`condition_edges`, |logFC| ≥ 0.5)

Rebuilding all 18 traits × 3 conditions from these edges reproduces every set in `results/ldsc/deg0…/gene_sets/` exactly (0 sets differ). The same check on deg75 also gives 0 differences.

Other stale text:
- `figures/deg0/NOTES_overview.md` is a copy of `notes/NOTES_overview.md` and describes the deg75 / `coloc_thr0.5` design.
- `figures/deg0/data/numbers_for_text.md` line 5 says "variant coloc_thr0.5". The label is hard-coded at `vis/heritability/05_numbers_for_text.py:34`.
- `figures/deg0_deg75_comparison/` is an older copy of `figures/comparison/` in which the deg75 columns are empty. Use `figures/comparison/`.

---

## 1. Pipeline map

**EXTRACT_DE** (`nf_ldsc_pipeline/modules/prepare.nf:6-22` → `bin/extract_de_results.py`)
- Input: the DE h5ad on CSD3 (`nextflow.config:67`).
- Filters:
  - Perturbations: on-target KD and `ontarget_significant` (`extract_de_results.py:55-58`); `n_total_de_genes ≥ --min-degs` (:61); `n_cells_target ≥ --min-cells` (:62).
  - Edges: `adj_p_value < padj` (:90) and `|zscore| ≥ z` (:91; NaN z is kept); self-edges dropped (:119).
- Output: `DE_results.csv`, published to `results/ldsc/<design>/` (`prepare.nf:7`). It is not present locally.
- The folder name encodes every filter (`modules/refs.nf:22-26`).

**MAKE_GENE_SETS** (`prepare.nf:26-49` → `bin/make_gene_sets_coloc.py`)
- Anchors: `coloc_dat.tsv` rows with `cell_type == CD4` and `H4 > 0.8`, with the Ensembl version stripped (`make_gene_sets_coloc.py:76-85`).
- Filter: |logFC| ≥ 0.5 (:69-71).
- Regulators: knockdowns with an edge into ≥ `min_reg_k` anchors (:97-108).
- Targets: genes with an edge from ≥ `min_tgt_k` anchor knockdowns (:110-121).
- Output: `results/ldsc/<design>/gene_sets/{study}_{cond}_{H4_genes|regulators_H4|targets_H4}.txt`.

**MUNGE_SUMSTATS** (`prepare.nf:53-71` → `bin/run_munge_sumstats.py`)
- Runs ldsc `munge_sumstats.py`, with `--N` from the study table (:135) and a signed statistic of beta or OR (:50-102).
- Output: `<workspace>/data/sumstats/{study}.sumstats.gz` (storeDir; on CSD3 only).

**LDSC_CHAIN** (`modules/ldsc_chain.nf`). One job per study × condition, in four steps:
1. **make_annot** (:39-45, `bin/run_make_annot.py`): one binary annotation per set, gene body ± `window_size` (10 kb).
2. **combine_annots** (:47-55, `bin/combine_annots.py`): drops sets with < 1,000 SNPs or < 3 genes (`combine_annots.py:84-88`). It writes `{cond}_combined.combine.txt` with the KEEP/DROP log and exits 3 if nothing is kept (`ldsc_chain.nf:18,53`).
3. **LD scores** (:57-58, `bin/run_ldsc_l2.py`): `--l2 --ld-wind-cm 1 --print-snps <hm3 no-MHC list>` (`run_ldsc_l2.py:60-65`).
4. **h2** (:61-63): `ldsc.py --h2` with `--ref-ld-chr baselineLD v2.2,<custom>`, `--w-ld-chr` set to the hm3 no-MHC weights, `--frqfile-chr`, `--overlap-annot --print-coefficients --print-cov`.

Output: `results/ldsc/<design>/ldsc_results/{study}/{cond}_combined.{results,log,cov,combine.txt}`.

**nf_ldsc_permutation** (`nf_ldsc_permutation/main.nf`). It reuses EXTRACT_DE and LDSC_CHAIN from the main pipeline (`main.nf:5,32-33`).
- **BUILD_EXPRESSION** (`bin/build_screen_expression.py`): per gene × condition, the median DESeq2 baseMean across contrasts, read from the h5ad.
- **PERM_GENE_SETS** (`bin/make_permutation_gene_sets.py`, matching in `bin/matching.py`): the real sets plus 200 pseudo-anchor sets, each expanded with the same rules.
- **LDSC_CHAIN**: run once per permutation.
- **COLLECT** (`bin/collect_permutation_ldsc.py`) writes, under `results/ldsc_permutation/<design>_bins4-5_knn20_seed42/`:
  - `{study}_{cond}/permutation_ldsc_perperm.csv`
  - `{study}_{cond}/permutation_ldsc_summary.csv`
  - `summary_all.csv`
  - `pooled_mean_z.csv`
  - `matching_log_summary.csv`

**vis/** (`vis/00_build_all.py`; design from `CH2_VARIANT`, `vis/common.py:35`). Scripts write to `build/<design>/`, and the build copies the outputs into `figures/<deg>/`.

| Script | Reads | Writes (figures/deg0/) |
|---|---|---|
| `01_coloc_summary_table.py` | `data/coloc_dat.tsv`, `diseases.csv` | `main/table_2_1_traits.{tex,csv}`, `data/table_2_1_eqtl_sources.csv` |
| `07_fig_2_1.py` (+ `06_anchor_coverage.py`) | gene sets, **deg75 edges** | `main/fig_2_1_overview.pdf`, `data/anchor_coverage.csv` |
| `05_perturbation_graph.py` | gene sets, **deg75 edges**, `heritability_long.csv` | `main/fig_2_2_graph_and_sets.pdf`, `data/{degrees,set_sizes,genome_coverage,largest_anchor_share,overview_numbers}.csv` |
| `04_jaccard_heatmaps.py` | gene sets (observed), **deg75 edges** (expected) | `main/fig_2_6a_…`, `supp/fig_s2{a,b,c,d}_…`, `data/jaccard_*.csv` |
| `03_condition_size_change.py` | gene sets | `supp/fig_s3_…`, `data/set_size_by_condition_tests.csv` |
| `02_gene_set_sizes_barplot.py` | gene sets | `supp/fig_s4_…` |
| `heritability/01_collect_results.py` | `LDSC_DIR/ldsc_results`, gene sets | `data/heritability/{heritability_long,ldsc_runs}.csv` |
| `heritability/02_fig_4_heritability.py` | `heritability_long.csv` | `main/heritability/fig_4_heritability.pdf` |
| `heritability/03_fig_s_forest.py`, `04_fig_s_scatter.py` | `heritability_long.csv` | `supp/heritability/fig_s_{heritability_forest,enrichment_vs_coverage,enrichment_vs_tau}.pdf` |
| `heritability/05_numbers_for_text.py` | `heritability_long.csv` | `data/numbers_for_text.md` |
| `heritability/plot_permutation_null.py` | `PERM_DIR/*/permutation_ldsc_perperm.csv` | `permutation/<study>/permutation_null_<cond>.png` |
| `permutation/fig_5_matched_null.py` | `PERM_DIR` per-perm CSVs and perm gene sets | `permutation/fig_5_matched_null.{pdf,png}` |
| `permutation/fig_s_null_histograms.py`, `table_s_matched_null.py` | `PERM_DIR` | `permutation/fig_s_null_histograms*`, `permutation/table_s_matched_null.{csv,tex}` |
| `permutation/fig_s_deg_filter.py` | `data/DE_*`, `data/permutations/overlap_nodeg/overlap_summary.csv` | `figures/comparison/fig_s_deg_filter.{pdf,png}` |
| `permutation/table_s_deg_filter.py` | both designs' `summary_all.csv` | `figures/comparison/table_s_deg_filter.{csv,tex}` |

### Reading the LDSC `.results` columns
- **Read** (the docstring at `vis/heritability/01_collect_results.py:13-17` cites ldsc `regressions.py`): `Prop._SNPs` = M_k / M. That is the annotation's share of reference SNPs (with `--frqfile-chr`, ldsc uses the MAF ≥ 5% count).
- **Interpretation** (ldsc conventions, not repo code):
  - `Prop._h2`: the share of h²g attributed to SNPs in the annotation, counting the overlap with all other annotations.
  - `Enrichment` = `Prop._h2` / `Prop._SNPs`.
  - `Enrichment_p`: a two-sided block-jackknife test that per-SNP h² inside the annotation equals per-SNP h² outside it. It is marginal, so it is not adjusted for the other annotations.
  - `Coefficient` (τ): the per-SNP effect conditional on every other annotation in the model (baselineLD plus the other two sets).
  - `Coefficient_z-score` = τ / SE(τ), from the jackknife.
- **Read**: τ* is computed at `01_collect_results.py:142-156`:
  - τ* = τ · sd(a) · M / h²g, with sd(a) = √(p(1−p)) and p = `Prop._SNPs`.
  - M / h²g = 1 / Σ_k τ_k p_k over all categories (:125).
  - SE(τ*) uses the same scale (:154).
  - p is one-sided, `norm.sf(Coefficient_z-score)` (:155); a two-sided version is also kept (:156).
  - BH is applied within the families {regulators + targets} and {anchors}, separately for enrichment and τ* (:167-176).
  - Negative `Prop._h2` is never called significant (:172, :180).
  - FDR = 0.05 (`hcommon.py:28`).

### Reading `summary_all.csv` (permutation)
**Read** (`collect_permutation_ldsc.py:130-160`). One row per study × condition × set:
- `real_*`: the real value. The real run is `perm == "real"`, i.e. the `permreal/` folder.
- `null_*_mean / _sd / _median / _p95`: computed over the non-missing nulls.
- `z_<stat>` = (real − null mean) / null SD (:157).
- `empirical_p_<stat>` = (1 + #{null ≥ real}) / (N + 1) (:123-127). With N = 200 the floor is 1/201 = 0.004975. It is one-sided (real larger than null).
- `<stat>` is `enrichment` or `coefficient_z`, the ldsc τ z-score. Note this is not τ* and not its p.
- Also: `real_size`, `null_size_*`, `n_null_dropped`, `n_null_empty`, `n_perm_completed`.

---

## 2. Analysis definition (for Methods)

| Setting | Value | Set at | ch2.tex says |
|---|---|---|---|
| On-target filter | on-target KD **and** significant on-target effect | `nf_ldsc_pipeline/nextflow.config:12`; `extract_de_results.py:55-58` | :69 "on-target knockdown" ✓ |
| Min cells | 50 | `nextflow.config:11` | :69 ✓ |
| Min DEGs per knockdown | **0** (deg75 run: 75) | `nextflow.config:10` | **:69 "at least 75 DEGs" ✗** |
| Edge padj | < 0.05 | `nextflow.config:15`; `extract_de_results.py:90` | caption :80 ✓ |
| Edge \|z\| | ≥ 2 | `nextflow.config:16`; `extract_de_results.py:91` | caption :80 ✓ |
| Edge \|logFC\| | ≥ 0.5 | `nextflow.config:17`; `make_gene_sets_coloc.py:69-71` | caption :80 ✓ |
| Self-edges | removed | `extract_de_results.py:119`; `make_gene_sets_coloc.py:102,115` | not stated |
| Min anchors per regulator | 1 | `nextflow.config:18` | not stated |
| Min perturbations per target | 1 | `nextflow.config:19` | not stated |
| Coloc cell type | CD4 | `nextflow.config:22` | ✓ |
| H4 threshold | > 0.8 | `nextflow.config:23`; `make_gene_sets_coloc.py:85` | not stated in Results |
| Window | ± 10 kb | `nextflow.config:24` | caption :80 ✓ |
| Min SNPs per annotation | 1,000 | `nextflow.config:25` | not stated |
| Min genes per annotation | 3 | `nextflow.config:26` | not stated; see note 1 |
| baselineLD | v2.2, 97 annotations | `nextflow.config:78-80`; 100 rows in each 3-set `.results` (97 + 3) | :100 ✓ |
| LD reference | 1000G Phase 3: EUR for EUR and Multi GWAS, EAS for EAS GWAS; GRCh37 or GRCh38 to match the GWAS | `modules/refs.nf:6-18`; `ldsc_runs.csv` → `ld_reference` (2 EAS, 14 EUR-GRCh37, 2 EUR-GRCh38 traits) | caption :109 mentions Multi→EUR ✓ |
| HapMap3, MHC removed | `--print-snps hm3_no_MHC`; weights `hm3_noMHC` | `nextflow.config:74,81`; `run_ldsc_l2.py:65` | not stated |
| LD window | 1 cM | `run_ldsc_l2.py:62` | not stated |
| Joint fit | anchors + regulators + targets + baselineLD, `--overlap-annot` | `ldsc_chain.nf:33,61-63` | :100 ✓ |
| BH families | {regulators + targets}, {anchors}; enrichment and τ* separately | `01_collect_results.py:167-176` | caption :109 ✓ |
| τ* test | one-sided, H1: τ* > 0 | `01_collect_results.py:155` | caption :109 ✓ |
| Null: matching | zero bin + 4 quantile bins for in- and out-degree, 5 expression bins | `nf_ldsc_permutation/nextflow.config:15-16`; `matching.py:99-140` | :118 "matched … on expression, in-degree, out-degree" ✓ |
| Null: knocked-down anchors | k-NN, k = 20 by \|Δ out-degree\|, ties kept, within the same (in-bin, expr-bin) cell, widened by L1 bin distance if < 20 | `nextflow.config:17`; `matching.py:177-195` | :118 "one of the 20 knockdowns closest in out-degree" ✓ (cell restriction not stated) |
| Null: unmeasured anchors | drawn from unmeasured genes with the same protein-coding status | `matching.py:208-211,263-265` | :118 ✓ |
| Null: pool exclusion | every coloc H4 gene for any trait | `make_permutation_gene_sets.py:98`; `matching.py:260,263` | :118 ✓ |
| Null: seed | 42; RNG `default_rng([42 + perm, cond_code])` | `nf_ldsc_permutation/nextflow.config:11`; `matching.py:244-248` | not stated |
| Null: number of permutations | 200 | `nf_ldsc_permutation/nextflow.config:10` | :118 ✓ |
| Null: runs | AITD (Rest, 8 h, 48 h), ASTCO (Rest, 48 h) | `nf_ldsc_permutation/nextflow.config:8-9` | :118 ✓ |
| Null: empirical p | (1 + #null ≥ real)/(N + 1) | `collect_permutation_ldsc.py:123-127` | :120 "0.005 smallest attainable" ✓ |

**Notes:**
1. **Read**: the min-genes filter shows up in only 1 of the 53 deg0 `combine.txt` files (OA Stim48hr, where the log line includes "genes"). The other 52 were written by an older `combine_annots.py` that had no gene filter. **Computed**: no fitted deg0 set has < 3 genes (`heritability_long.csv` → `n_genes`, `status`), so the outcome is the same. The OA Stim48hr targets (1 gene, 3,002 SNPs) were dropped by the gene filter, but they are labelled "dropped (< 1,000 SNPs)" (`hcommon.py:34`).
2. **Read**: in deg0, many more anchors are matched by k-NN, because any anchor with out-degree > 0 counts as a knockdown. `matching_log_summary.csv` → `n_knn_anchors`: deg0 AITD 17 / 19 / 15 and ASTCO 10 / 10, versus deg75 1 / 3 / 3 and 1 / 5. Unmeasured anchors: AITD 19, ASTCO 6 in both designs.
3. `run_munge_sumstats.py` has no `--merge-alleles` flag (grep). It is not referenced in ch2.tex.

---

## 3. Number-by-number changes

Sources:
- **OV**: `data/overview_numbers.csv`
- **NFT**: `data/numbers_for_text.md`
- **HL**: `data/heritability/heritability_long.csv`
- **SUM**: `results/ldsc_permutation/<design>…/summary_all.csv`
- **REB**: computed from the rebuilt edges (§0)

All files are under `figures/<deg>/` unless stated. A "deg0 (figures)" value that §0 marks as built from deg75 edges is given only for reference; use the REB value.

### Abstract / Introduction

| Line | Current text | deg75 | deg0 | Source |
|---|---|---|---|---|
| :31 | "12 IMDs, alongside 6 control traits" | 12 / 6 | same | `main/table_2_1_traits.csv` → `Class` |
| :31, :69 | "12,779 perturbed genes" / "12,779 genes targeted" | — | — | not mappable (see the end of §3) |
| :48 | "targeting 12,799 genes" | — | — | not mappable; conflicts with :31 and :69 |
| :33 | "enriched for IMD heritability but not for control traits" | IMD 47/66, control 2/18 | IMD 47/68, control 1/21 | NFT "Expanded sets…" bullets; HL `enrichment_sig`, `group` |
| :35 | "only the colocalised genes … more enriched than expected, while their regulator and target sets were not" | 3/20 tests p ≤ 0.05 | 5/20 tests p ≤ 0.05 | SUM → `empirical_p_*` (§4) |

### Results: anchors and graph (:57–91)

| Line | Current text | deg75 | deg0 | Source |
|---|---|---|---|---|
| :61 | "between 3 and 63 anchor genes" | 3–63 | same | `table_2_1_traits.csv` → `Coloc genes` |
| :61 | Jaccard IBD/CD 0.37, RA 0.37, asthma 0.28 | 0.37 / 0.37 / 0.28 | same (files identical) | `data/jaccard_anchors_observed.csv` |
| :69 | "894, 970 and 934 met these criteria" | 894 / 970 / 934 knockdowns with ≥ 1 edge (897 / 971 / 941 pass the filters) | **4,458 / 4,645 / 4,598** with ≥ 1 edge (6,838 / 7,112 / 7,156 pass) | OV `regulator_universe` (deg75); REB (deg0) |
| :69 | "about 70% of anchors (237-241 of 344) contributed regulators" | 240 / 237 / 241 | **242 / 239 / 243** (70–71%) | `anchor_coverage.csv` (deg75); REB |
| :69 | "only 16-24 (5-7%) were themselves strong knockdowns" | 16 / 23 / 24 | **91 / 99 / 100 (26–29%)** | same |
| :69 | "about 30% (103-106) contributed to neither" | 103 / 106 / 103 | 101 / 104 / 101 | same |
| :69 | "Four traits … no targets in any condition" | AST(EAS), UC, OA, IS | **none**; empty: AST(EAS) Rest, 8 h; ADFH 8 h | `set_sizes.csv` → `n_genes` |
| :69 | "ADFH and T2D had none in some conditions" | ADFH Rest, 8 h; T2D Rest | ADFH 8 h only | same |
| :71 | "median knockdown changed 67, 78, and 59 genes" | 67 / 78 / 59 | **3 / 3 / 3** | OV `out_degree_median` (deg75); REB |
| :71 | "largest changed up to 4,206" | 4,206 | 4,206 (99th pct 518 / 818 / 605, was 1,067 / 1,857 / 1,046) | OV; REB |
| :71 | "CD3E, ZAP70, and LCP2" | top 3 at 8 h | same at 8 h | REB |
| :71 | "in-degree … median 7-12, maximum of about 200" | 7 / 12 / 7; max 185 / 162 / 177 | **8 / 13 / 8; max 251 / 189 / 194** | OV (deg75); REB |
| :71 | "TXNIP, SESN1, and FDXR" | Rest: TXNIP; 48 h: SESN1, FDXR | Rest: TXNIP, PSAT1, GNLY; 8 h: IL22, IL5, TXNIP; 48 h: SESN1, IL3, CXCL8 | REB |
| :73 | "median regulator set contained 16%, 22%, and 19% of all strong knockdowns" | 15.9 / 22.4 / 19.5 | **3.7 / 5.0 / 4.4** (figures say 18.4 / 24.1 / 21.8, but against the deg75 denominator) | OV `regulator_set_pct_universe_median`; REB |
| :73 | "largest contained up to 51%" | 50.6 | **12.7** (figures: 60.7) | OV `…_max`; REB |
| :73 | "regulator sets … 1.5-fold larger at 8hr" | 2^0.627 = 1.54 | 2^0.538 = **1.45** | `set_size_by_condition_tests.csv` → `median_log2fc_Stim8hr` |
| :73 | "target sets 1.9-fold larger" | 2^0.942 = 1.92 (n = 12) | 2^0.713 = **1.64** (n = 16) | same; `n_diseases` |
| :73 | "48hr … closer to their resting state set sizes (1.2-fold)" | regs 1.16, targets 1.15 | regs **1.10**, targets **0.79** | `median_log2fc_Stim48hr` |
| :73 | "regulators 0.41-0.69% of reference SNPs" | **0.38 / 0.59 / 0.40** (the text already disagrees with deg75) | 0.42 / 0.64 / 0.47 | OV `pct_snps_median_regulators` |
| :73 | "targets 0.46-1.14%" | 0.55 / 1.14 / 0.45 | **0.29 / 1.14 / 0.49** | OV `pct_snps_median_targets` |
| :73 | "0.05% for anchors" | 0.054 | 0.054 | OV `pct_snps_median_anchors` |
| :75 | "In 25 of the 39 non-empty target sets, every gene came from a single anchor" | 25 / 39 | **11 / 51** (figures: 1 / 51, deg75 edges) | `largest_anchor_share.csv` → `top_share` (deg75); REB |
| :75 | RASGRP1, CD247, UBE2L3, TUFM as shared dominant anchors | RASGRP1 ×5, TUFM ×5, TRAF3 ×4, UBE2L3 ×3, CD247 ×2 | single-anchor sets now come from SOCS2 ×3, NDUFS2 ×2, BRAP ×2, TNFRSF14, SUOX, PTGER4, STN1 | same |
| :75 | "largest anchor contributed a median of 33% of a trait's regulators" | 0.328 | **0.314** (figures: 0.296) | `largest_anchor_share.csv` → `top_share` (regulators); REB |
| :91 | "about 900-970 strong knockdowns" | 894–970 | **4,458–4,645** | as :69 |

### Results: heritability (:100–115)

| Line | Current text | deg75 | deg0 | Source |
|---|---|---|---|---|
| :100 | "97 baselineLD v2.2 annotations" | 97 | 97 | rows in `results/ldsc/<d>/ldsc_results/*/*.results` |
| :102 | "Of the 66 expanded sets for IMD diseases, 47 were significantly enriched" | 47 / 66 | **47 / 68** | NFT; HL `enrichment_sig` |
| :102 | "against 2 of 18 for controls" | 2 / 18 (IS 8 h regulators; T2D 8 h targets) | **1 / 21** (IS 8 h regulators, q = 0.037) | same |
| :102 | "Regulator sets were enriched for 7, 8, and 10" | 7 / 8 / 10 of 12 | **8** / 8 / 10 of 12 | NFT table |
| :102 | "median enrichment of 5.2, compared to 1.4" | 5.21 vs 1.37 | **5.37 vs 1.99** | NFT "Median log2 enrichment" (median enrichment in brackets) |
| :102 | "Target sets were enriched for 6, 8, and 8 of the 10 IMD GWAS" | 6/10, 8/10, 8/10 | **6/11, 8/11, 7/10** | NFT table |
| :102 | "median enrichment of 3.3" | 3.28 | **3.53** | NFT |
| :104 | "No expanded set had a significant τ*" | 0 | **2** (§4) | HL `tau_star_sig` |
| :104 | "strongest six … BH-adjusted p-values of 0.06-0.07" | 0.057–0.074 | 0.031, 0.044 (significant); then 0.073, 0.096 ×3 | HL `tau_star_fdr` |
| :104 | "25 of 66 had nominal one-sided p < 0.05" | 25 / 66 | **27 / 68** | HL `tau_star_p`, IMD expanded |
| :104 | SLE Rest regulators, "enrichment -11.8" | Prop._h2 −0.0047, enr −11.8 | **positive**: Prop._h2 0.0082, enr 12.9, 27 genes | HL `prop_h2`, `enrichment` |
| :104 | "5,201 cases" | 5,201 | 5,201 | `vis/diseases.csv` → `n_cases` |
| :113 | "regulator sets … higher enrichment … higher τ*" | Spearman(enrichment z, τ z) = 0.89 (n = 48) | 0.86 (n = 48) | **Computed** from HL `enrichment_z`, `tau_z` |
| :113 | "targets: τ* stayed close to zero" | median τ* 0.051; ρ = 0.35 (n = 36) | median τ* 0.044; ρ = 0.48 (n = 41) | **Computed** from HL |

### Results: matched null (:118–123)

| Line | Current text | deg75 | deg0 | Source |
|---|---|---|---|---|
| :118 | "200 null expansions", "20 knockdowns", two traits / 5 runs | ✓ | ✓ | §2 |
| :120 | "enrichment 27-76" (anchors) | 27.2–75.8 | 27.2–75.8 | SUM `real_enrichment` (anchors) |
| :120 | "null means of 1.7-2.9" | 1.71–2.86 | **1.53–2.41** | SUM `null_enrichment_mean` (anchors) |
| :120 | "empirical p = 0.005" | 0.004975 | 0.004975 | SUM |
| :120 | "empirical p 0.035-0.83 for enrichment" | enrichment 0.035–0.43 (0.83 is the max for **coefficient z**) | enrichment **0.005–0.48**; coef z 0.005–0.59 | SUM `empirical_p_enrichment`, `_coefficient_z` (expanded) |
| :120 | "Only 3 of the 20 comparisons … p ≤ 0.05, all for AITD at 48hr" | 3 | **5**, not all AITD 48 h (§4) | same |
| :120 | "targets: enrichment p = 0.035, coefficient z p = 0.005; regulators: enrichment p = 0.050" | 0.0348, 0.0050, 0.0498 | AITD 48 h targets: enr 0.085, coef z 0.005; AITD 48 h regs: enr 0.010, coef z 0.020 | same |
| :120 | "above the null mean in 18 of the 20" | 18 / 20 | **16 / 20** | **Computed**: SUM `real_*` > `null_*_mean` |
| :123 | "mean coefficient z of 1.4-2.4" (null regulators) | 1.42–2.40 | 1.46–2.42 | SUM `null_coefficient_z_mean` (regulators) |
| :123 | real regulator coef z (implied "close") | 1.64–2.88 | 1.95–3.39 | SUM `real_coefficient_z` |
| :123 | recovery "66% (AITD) and 49% (ASTCO) of the real regulator sets" | 65.8 / 48.4 | **53.4 / 43.2** | `vis/permutation/pcommon.py` `recovery("Rest")` on PERM_DIR (Fig. 5C) |
| :123 | "only about 8% of the target sets" | **0.6 / 6.5** | **2.3 / 7.0** (95% ranges 0.5–7.7 / 1.8–20.3) | same |

**Update:** `fig_s_deg_filter.py` panel C now uses the same recovery as Fig. 5C (`pcommon.recovery` on each design's permutation gene sets), one point per permutation run. Before this it read `overlap_summary.csv`, which gave targets deg75 1.2 / 6.5% and no-DEG 2.1 / 6.8%. Panel B still reads `overlap_summary.csv`.

### Numbers I could not map to a source
- **12,779** (:31, :69) and **12,799** (:48). `data/DE_stats.suppl_table.csv` has 11,526 distinct `target_contrast` (11,287 / 11,415 / 11,281 per condition). Neither number is in the repo.
- **"12 primary CD4 T cell eQTL studies"** (:57). See §6.
- **Drug-target claims** (:33 "IL-5, PDE and ALOX5 inhibitors"; :35 "or drug targets"). The only code is `permutation_analysis/scripts/drug/`, which reads `data/gene_sets/*` and `DE_results_strong.csv` (deg75-era). No deg0 drug results exist.
- **"A degree-preserving null fully reproduced the overlap between diseases' regulator sets"** (:35). No degree-preserving overlap null in `vis/`. The expected Jaccard in `04_jaccard_heatmaps.py` samples uniformly from the universe (`notes/NOTES_overview.md` "Interpretation").
- **"3,341 strong knockdowns"**: not in ch2.tex. It appears only in `notes/NOTES_overview.md:53,293` as unreproduced. **Computed**: distinct knockdowns across conditions are 1,567 passing the filters (deg75) or 7,857 (deg0), and 1,559 / 6,416 with ≥ 1 edge. None is 3,341.

---

## 4. Claims that change meaning

1. **"No expanded set had a significant τ\* after correction"** (:104), the Fig. 4 title "but not conditionally" (:109), the Fig. S7 title (:354), and "none reached significance" (:113).
   - deg0 HL `tau_star_sig` (BH within expanded sets, one-sided):

     | Trait | Condition | Set | n genes | τ* (SE) | one-sided p | q |
     |---|---|---|---|---|---|---|
     | Autoimmune thyroid disease | 48 h | regulators | 489 | 0.330 (0.097) | 4.3e-4 | 0.031 |
     | Rheumatoid arthritis (EAS) | 8 h | regulators | 225 | 0.262 (0.085) | 1.0e-3 | 0.044 |

   - Both are also enrichment-significant (q < 0.001). No target set and no control set is τ*-significant.
   - The numbers in Fig. S7's caption at :354 ("Regulator sets lie along a gradient just below the τ* threshold") change: two now sit above it.

2. **Control-trait leak** (:102 "2 of 18"; abstract :33).
   - deg75: 2/18, namely Ischaemic stroke 8 h regulators (q = 0.048) and Type 2 diabetes 8 h targets (q = 0.011).
   - deg0: 1/21, Ischaemic stroke 8 h regulators (35 genes, enrichment 7.7, q = 0.037).
   - The denominator grows because UC, ADFH, IS and T2D targets are now non-empty.

3. **SLE negative Prop._h2 caveat** (:104, "One estimate, for SLE regulators at rest…").
   - deg0: no fitted set has `prop_h2` < 0 (NFT line 7: "none").
   - SLE Rest regulators is now 27 genes, Prop._h2 0.0082, enrichment 12.9, q = 0.35.
   - The whole caveat, including "We excluded it from these counts", has no deg0 counterpart.

4. **Empty versus dropped sets** (supports :69, :102 denominators, and the Fig. 4 caption's grey cells and ×).
   - deg75: 15 empty, 5 dropped, 4 not run, 9 failed. deg0: 3 empty, 14 dropped, 2 not run, 9 failed (`ldsc_runs.csv` / NFT "Missing runs").
   - Of the 15 deg75 empty sets, in deg0 four are now fitted, all tiny: UC Rest (4 genes) and 8 h (5), ADFH Rest (4), IS Rest (6). T2D Rest (38) is also fitted. Eight are dropped for < 1,000 SNPs or < 3 genes (1–5 genes each). Two remain empty: AST(EAS) Rest and 8 h.
   - ADFH Rest anchors and regulators move from "not run" to "dropped".
   - **Interpretation:** the extra fitted IMD target set is UC Rest, with 4 genes. Denominators such as "6/11" include sets this small.

5. **Strong knockdowns: 894/970/934 (:69, :91) and "3,341"**
   - The deg0 graph has 4,458 / 4,645 / 4,598 knockdowns with ≥ 1 edge, and the median out-degree falls from 67–78 to 3 (REB).
   - "Because regulators are drawn only from strong knockdowns" (:73) and "limited pool of about 900-970 strong knockdowns" (:91) no longer describe the design.
   - The median regulator set falls from 16–22% to 4–5% of knockdowns with an effect.
   - **Interpretation:** the argument at :91 that overlap follows from a small pool plus hubs rests on a 5× larger pool in deg0. Observed regulator overlap is only somewhat lower. Median Jaccard for IMD pairs is 0.27 / 0.40 / 0.37 (deg0) vs 0.32 / 0.46 / 0.42 (deg75), and for other pairs 0.12 / 0.17 / 0.10 vs 0.14 / 0.20 / 0.11 (**Computed** from `jaccard_regulators_*_observed.csv`).

6. **"Target sets reflect the effects of a small number of anchors"** (:75 heading and text; Fig. 2.2E caption :80; Fig. S target overlap caption :347).
   - deg0: 11 of 51 non-empty target sets come from one anchor (deg75: 25 of 39).
   - The median number of contributing anchor knockdowns per target set is 6 (deg75: 1), and the dominant anchors are different (REB).
   - Target-set Jaccard ≥ 0.9: 1 pair at Rest and 0 at 8 h and 48 h, versus 2 / 1 / 2 (**Computed**).

7. **Anchors as knockdowns** (:69; Fig. 2.1B caption :65 "Most anchors contribute only regulators"; "*, no targets in any condition").
   - deg0: 91–100 of 344 anchors are knockdowns with an effect (was 16–24).
   - "Regulators only" is 141–152 of 344 (41–44%), so not "most".
   - No trait lacks targets in every condition, so the "*" marks nothing.

8. **Matched null** (:120, :123; Fig. 5 title :128; abstract :35).
   - Expanded-set tests with empirical p < 0.05 (SUM; there are no ties at 0.05):

     | Study × condition × set | deg75 enr p | deg75 coef-z p | deg0 enr p | deg0 coef-z p |
     |---|---|---|---|---|
     | AITD Rest regulators | 0.328 | 0.129 | 0.085 | **0.040** |
     | AITD 48 h regulators | **0.0498** | 0.085 | **0.0100** | **0.0199** |
     | AITD 48 h targets | **0.0348** | **0.0050** | 0.085 | **0.0050** |
     | ASTCO 48 h regulators | 0.060 | 0.826 | **0.0050** | 0.592 |

   - At the 1/201 floor (0.004975): AITD 48 h targets coefficient z in both designs, ASTCO 48 h regulators enrichment in deg0 only, and all anchors in both.
   - BH within each statistic and design over the 10 expanded sets (`figures/comparison/table_s_deg_filter.csv` → `*_q_*`): the smallest q is 0.050 in deg0 (three cells) and 0.050 in deg75 (one cell). None is < 0.05 in either design.
   - Real values above the null mean: 16/20 (deg0) vs 18/20 (deg75).
   - "all for autoimmune thyroid disease at 48hr" (:120) no longer holds: ASTCO 48 h regulators and AITD Rest regulators are new.
   - **Interpretation:** deg0 gives more nominal hits on the regulator side. None survives BH at 0.05, which is the same conclusion as for deg75.

9. **Fig. 5C recovery** (:123: "66% … 49% … about 8%").
   - From PERM_DIR via `pcommon.recovery("Rest")`, median (95% range) over 200 draws:
     - deg0: regulators 53.4% (AITD), 43.2% (ASTCO); targets 2.3% (0.5–7.7), 7.0% (1.8–20.3).
     - deg75 rerun: regulators 65.8%, 48.4%; targets 0.6% (0.0–9.3), 6.5% (0.7–19.7).
   - "About 8%" matches neither design. The earlier ~8% came from an older external CSV (`data/permutations/figures/source_data/matching_check_knn_draws.csv`, not present).

10. **Size by condition** (:73 "48hr … closer to resting"; S3 caption :340).
    - deg0 median target log2FC at 48 h is −0.34, so 48 h target sets are smaller than at Rest. In deg75 they were larger (+0.20).
    - "Largest at 8 h" still holds: median regulators 164.5 / 234 / 204, targets 103.5 / 229.5 / 123 (`set_sizes.csv`).

---

## 5. Figures and tables

| ch2.tex | Current file | deg0 file | Caption issues for deg0 |
|---|---|---|---|
| :59 Table `tab:traits` | `figures/ch2/table_2_1_traits` | `figures/deg0/main/table_2_1_traits.tex` (design-independent) | :59 uses `\include` for a file in a subfolder; `\input` is the usual command (the build NOTES say `\input`) |
| :64 Fig. `study_design_and_anchors` | `fig_2_1_overview.pdf` | `figures/deg0/main/fig_2_1_overview.pdf` | **Panel B built from deg75 edges (§0).** :65 says "Regulators are strong knockdowns" and "* no targets in any condition", both wrong for deg0 (§4.7) |
| :79 Fig. `graph_and_sets` | `graph_and_sets.pdf` | `figures/deg0/main/fig_2_2_graph_and_sets.pdf` | **A, B, the D dashed line and E built from deg75 edges.** :80 says "per strong knockdown", "dashed line marks all strong knockdowns", "(E) Target sets mostly come from a single anchor", and the edge list omits the DEG filter (0) |
| :86 Fig. `regulators_overlap` | `supp/regulators_overlap.pdf` | closest is `figures/deg0/supp/fig_s2a_regulator_overlap_observed.pdf` | file names differ; check the panel layout matches. The caption claims still hold (§4.5) |
| :108 Fig. `enrichment_tau_heatmap` | `heritability/enrichment_tau_heatmap.pdf` | `figures/deg0/main/heritability/fig_4_heritability.pdf` | title "but not conditionally" is wrong (§4.1) |
| :127 Fig. `matched_null` | `heritability/matched_null.pdf` | `figures/deg0/permutation/fig_5_matched_null.pdf` | title "but their expansions are not": see §4.8. Panel A run (ASTCO Rest) matches `fig_5_matched_null.py:31` ✓ |
| :339 Fig. S `set_size_by_condition` | `supp/set_size_by_condition.pdf` | `figures/deg0/supp/fig_s3_set_size_by_condition.pdf` | title holds; 48 h targets now below Rest (§4.10) |
| :346 Fig. S `targets_overlap` | `supp/targets_overlap.pdf` | `figures/deg0/supp/fig_s2c_target_overlap_observed.pdf` | "Blocks of near-complete overlap … share an anchor" mostly gone (§4.6) |
| :353 Fig. S `enrichment_vs_tau` | `supp/heritability/enrichment_vs_tau.pdf` | `figures/deg0/supp/heritability/fig_s_enrichment_vs_tau.pdf` | "Regulator sets lie along a gradient just below the τ* threshold" is wrong: two lie above (§4.1) |
| :360 Fig. S `baseline_expression_in_degree_bias` | `baseline_expr_in_degree_bias.png` | **no generated file** | empty caption; label never `\ref`'d |
| :365 (commented) `table_matched_null` | `heritability/table_matched_null` | `figures/deg0/permutation/table_s_matched_null.tex` | — |

**Generated but not referenced in ch2.tex:**
- `main/fig_2_6a_regulator_overlap_8h.pdf` (a copy sits in `Thesis/Chapter_1/figures/ch2/` but is not `\includegraphics`'d)
- `supp/fig_s2b_regulator_overlap_excess.pdf`, `supp/fig_s2d_target_overlap_excess.pdf` (expected values from deg75 edges, §0)
- `supp/fig_s4_stacked_set_sizes.pdf`
- `supp/heritability/fig_s_heritability_forest.pdf`, `fig_s_enrichment_vs_coverage.pdf`
- `permutation/fig_s_null_histograms.pdf` (+ PNGs), `permutation/<study>/permutation_null_*.png`
- `figures/comparison/fig_s_deg_filter.pdf`, `table_s_deg_filter.tex`

**Sensitivity material.** Interpretation of where it fits:
- `fig_s_deg_filter`: cite at :69, where the knockdown filter is defined. It shows deg75 vs added knockdowns (A) and set sizes (B).
- `fig_s_deg_filter` panel C and `table_s_deg_filter` (`\label{tab:deg_filter_perm}`): cite at :120–123, after the matched-null results, and in Methods. The table holds the deg75-vs-deg0 empirical p and q side by side.
- The commented-out ":122" line is another natural anchor.

---

## 6. Other fixes

- **QUESTION / TODO notes:**
  - :44 `\textit{QUESTION: Is it worth applying … inspre/adapre …}`
  - :93–98 "Some unanswered questions" list. :96 (bold) argues against the 75-DEG filter that deg0 removes. :97 is a TODO about heatmap font size.
- **Duplicated sentence:** :42 ends "Whether expanding colocalised genes to their neighbours in a perturbation-response graph shows the same biases has not been tested." :48 opens with a longer version of the same sentence.
  - Within :48, the screen is also introduced twice: "genome-scale Perturb-seq screens have been performed in primary CD4⁺ T cells…" and then "\citealt{zhu_genomescale_2026} recently performed a genome-scale Perturb-seq screen…".
- **12,799 vs 12,779:** :48 has 12,799; :31 and :69 have 12,779. Neither is verifiable locally (§3).
- **"12 … eQTL studies"** (:57): `figures/deg0/data/table_2_1_eqtl_sources.csv` and the Table 2.1 column `CD4+ eQTL studies` give 2–7 studies per trait. `coloc_dat.tsv` (CD4) has 28 `blood_cell` datasets from 7 studies (suffixes OneK1K, Randolph, Sch, UT, Perez, BP, Bo; mapping marked unverified in `01_coloc_summary_table.py`).
- **Typos and grammar:**
  - :57 "12 immune-mediated disease (IMDs)" should read "diseases"
  - :75 "traits(Fig." is missing a space; :61 and :71 have "Fig.\ref" with no space
  - :91 "so that in combination with the skewed out-degree distributions and the as a result large regulator set sizes leads to"
  - :100 "an an notation" and "memborship"
  - :104 "probably caused by. the small"
  - :115 "comapred"
  - :347 "shared anchors.} . Jaccard" has a stray full stop
  - :354 "theshold"
  - "8hr", "48hr" (:69–:120) vs "8 h", "48 h" (captions): inconsistent units
- **Abbreviations:**
  - Never expanded: GWAS, eQTL, CRISPRi, FDR, BH (used at :104 before the caption defines Benjamini-Hochberg at :109), EAS / EUR (trait labels).
  - SLE is used at :75 before any definition.
  - IMD is defined in both the abstract and :48.
  - `cleveref` is loaded (:18) but only `\ref` is used.
