# Chapter 2 — Methods facts

Reference for writing the Methods. Every value has a source as `file:line` (paths from the repo root `Chapter_2/` unless marked `~/PhD/...`) or the command/output it came from. Generated 2026-11-26 by reading the code and the results folders. No files other than this one were modified.

**How to read "used by the runs".** No Nextflow `.nextflow.log`, `params` file or work directory is stored locally, and **`runs_all.yaml` does not exist** (searched `Chapter_2/` and `~/PhD/` to depth 6: NOT FOUND). Values marked "used" are therefore taken from what the run left behind: the results folder name (built by `nf_ldsc_pipeline/modules/refs.nf:35-42`), the LDSC `.log` "Call:" block, `.combine.txt` files, and the published tables. Where these can't settle a value, it says so.

**Main design.** The chapter text matches the **deg0** variant (`deg0_cells50_ot1_p0.05_z2.0_lfc0.5_h40.8_k1-1_w10000_snp1000`); every number checked in §Mismatches B reproduces from deg0 outputs. deg75 is the sensitivity design. Note that `vis/common.py:35` defaults `CH2_VARIANT` to **deg75**, so deg0 figures need `CH2_VARIANT=deg0_...` set when building.

---

## 1. Data

### 1a. Colocalisation input

| Item | Value | Source |
|---|---|---|
| File | `data/coloc_dat.tsv` (cluster: `{workspace}/data/coloc_dat.tsv`), 221,993 rows, 25 GWAS studies (`imd` column) | `nf_ldsc_pipeline/nextflow.config:70`; `python` row count on `data/coloc_dat.tsv` |
| Cell-type filter | `cell_type == "CD4"` (68,730 rows) | config `cell_type='CD4'` `nf_ldsc_pipeline/nextflow.config:24` → `--cell-type` `modules/prepare.nf:54` → `bin/make_gene_sets_coloc.py:93`; script default also CD4 (`:33`) |
| PP.H4 threshold | **H4 > 0.8** (strict `>`). Set in 3 places: config 0.8 (`nextflow.config:25`, **used**); `make_gene_sets_coloc.py` default **0.5** (`:35`, overridden); `make_permutation_gene_sets.py` default 0.8 (`:71`). No row has H4 exactly 0.8, so `>` vs `≥` makes no difference | `bin/make_gene_sets_coloc.py:100`; `nf_ldsc_permutation/bin/matching.py:85`; folder name `_h40.8_` |
| H3 sets | Not built: `--h4-only` is passed and is `store_true, default=True`, so it is always on. `--h3-threshold` default 0.5 is unused | `modules/prepare.nf:57`; `bin/make_gene_sets_coloc.py:34,36,165` |
| Gene ID handling | Ensembl version suffix stripped (`\..*`) | `bin/make_gene_sets_coloc.py:95`; `matching.py:88` |
| eQTL datasets (CD4) | 28 `blood_cell` datasets across 7 eQTL resources (grouped by the suffix of `blood_cell`): OneK1K, Perez, Randolph, BLUEPRINT (`BP`), DICE/Schmiedel (`Sch`), ImmuNexUT (`UT`), Bossini-Castillo (`Bo`). The code comment calls this mapping "unverified" | `vis/01_coloc_summary_table.py:12-15,32-40,53`; counts from `data/coloc_dat.tsv` |
| `exp_type` | Both "Sorted cell" (bulk sorted cells) and "Single cell" eQTLs are included; there is no filter on `exp_type` | `data/coloc_dat.tsv`; no filter in `make_gene_sets_coloc.py:91-97` |
| eQTL studies per trait | 2–7 (Table 2.1 column "CD4+ eQTL studies") | `figures/deg0/main/table_2_1_traits.csv` |
| Anchor definition | For each trait (`imd == study`): unique `Gene_id` with CD4 and H4 > 0.8, pooled over all CD4 eQTL datasets and conditions. Same set in every culture condition | `bin/make_gene_sets_coloc.py:143-157` |
| Anchors per trait | 3–63; 344 trait–anchor pairs, 232 unique genes over the 18 traits | `figures/deg0/main/table_2_1_traits.csv`; `figures/deg0/data/overview_numbers.csv` (`anchors_total=232`); computed from `coloc_dat.tsv` |
| Anchor biotypes (CD4, H4>0.8 rows) | protein_coding 1,449; lncRNA 99; pseudogenes 35; miRNA 3; snRNA 2 | computed from `data/coloc_dat.tsv` |
| Study not in coloc table | Warns and writes empty gene sets | `bin/make_gene_sets_coloc.py:102-110` |

### 1b. GWAS (18 traits)

Raw input path is `{workspace}/data/GWAS/{study}.tsv.gz` (`modules/prepare.nf:77`, `nextflow.config:72`). The munged output is `{workspace}/data/sumstats/{study}.sumstats.gz` (`prepare.nf:65`, `nextflow.config:73`). Neither is stored locally. `ancestry`, `build`, `N`, `N_cases` and `N_controls` come from `data/GWAS_study_info.csv` (line given). The LD reference "used" is the `--frqfile-chr` prefix in each deg0 `Rest_combined.log`. Ancestry→panel rule: EAS→EAS panel, EUR **and Multi**→EUR panel (`nf_ldsc_pipeline/modules/refs.nf:9-12`).

| Trait (study id) | GWAS_study_info.csv line | Ancestry | Build | N (cases / controls) | LD reference used (S-LDSC) | Sumstats SNPs read / regression SNPs |
|---|---|---|---|---|---|---|
| AST_Sakaue_doi1011012020102320213652_1 | 2 | EAS | GRCh37 | 175,948 (13,015 / 162,933) | 1000G EAS, GRCh37 | 5,057,087 / 1,044,055 |
| AITD_Saevarsdottir_32581359_1 | 3 | EUR | GRCh38 | 755,406 (30,234 / 725,172) | 1000G EUR, GRCh38 (hg38) | 26,945,352 / 1,183,307 |
| ADFH_Jansen_30617256_1 (ALZ proxy) | 4 | EUR | GRCh37 | 455,258 (71,880 / 383,378) | 1000G EUR, GRCh37 | 10,231,199 / 1,185,562 |
| ASTAO_Ferreira_30929738_1 | 5 | EUR | GRCh37 | 327,253 (26,582 / 300,671) | 1000G EUR, GRCh37 | 7,245,035 / 1,165,995 |
| ASTCO_Ferreira_30929738_1 | 6 | EUR | GRCh37 | 314,633 (13,962 / 300,671) | 1000G EUR, GRCh37 | 7,274,747 / 1,166,063 |
| ATD_BuduAggrey_37794016_1 | 7 | EUR | GRCh37 | 864,982 (60,653 / 804,329) | 1000G EUR, GRCh37 | 9,293,563 / 1,181,810 |
| CD_DeLange_28067908_1 | 8 | EUR | GRCh37 | 40,266 (12,194 / 28,072) | 1000G EUR, GRCh37 | 7,267,871 / 1,150,097 |
| IBD_DeLange_28067908_1 | 9 | EUR | GRCh37 | 59,957 (25,042 / 34,915) | 1000G EUR, GRCh37 | 7,320,189 / 1,150,510 |
| IS_Sakaue_34594039_1 | 10 | Multi | GRCh37 | 658,807 (34,593 / 624,214) | 1000G EUR, GRCh37 (ancestry mismatch) | 8,278,699 / 1,186,810 |
| MYOI_Sakaue_34594039_1 | 11 | Multi | GRCh37 | 623,029 (35,909 / 587,120) | 1000G EUR, GRCh37 (ancestry mismatch) | 8,278,683 / 1,186,810 |
| OA_McDonald_36411363_3 | 12 | Multi | GRCh37 | 469,444 (133,506 / 335,938) | 1000G EUR, GRCh37 (ancestry mismatch) | 6,929,019 / 944,226 |
| RA_Ishigaki_36333501_1 | 13 | EAS | GRCh37 | 173,633 (11,025 / 162,608) | 1000G EAS, GRCh37 | 7,851,865 / 1,043,278 |
| RA_Ishigaki_36333501_2 | 14 | EUR | GRCh37 | 97,173 (22,350 / 74,823) | 1000G EUR, GRCh37 | 9,729,861 / 1,184,871 |
| SCZ_Pardiñas_29483656_1 | 15 | EUR | GRCh37 | 105,318 (40,675 / 64,643) | 1000G EUR, GRCh37 (fit failed, §9) | 6,500,474 / — (0 after merge) |
| SLE_Bentham_26502338_1 | 16 | EUR | GRCh37 | 14,267 (5,201 / 9,066) | 1000G EUR, GRCh37 | 6,612,220 / 1,163,813 |
| T1D_Robertson_34127860_1 | 17 | Multi | GRCh38 | 59,527 (22,153 / 37,374) | 1000G EUR, GRCh38 (ancestry mismatch) | **571,280 / 65,762** |
| T2D_Xue_30054458_1 | 18 | Multi | GRCh37 | 659,316 (62,892 / 596,424) | 1000G EUR, GRCh37 (ancestry mismatch) | 4,280,790 / 999,085 |
| UC_DeLange_28067908_1 | 19 | EUR | GRCh37 | 45,975 (12,366 / 33,609) | 1000G EUR, GRCh37 | 7,282,571 / 1,150,227 |

- Source of the last column: the lines "Read summary statistics for … SNPs" and "After merging with regression SNP LD, … SNPs remain" in `results/ldsc/deg0_…/ldsc_results/<study>/Rest_combined.log`.
- The multi-ancestry flag (`ld_mismatch`) is computed in `vis/heritability/01_collect_results.py:204-208`, and the asterisk is added in `vis/heritability/hcommon.py:75-79`.
- `vis/diseases.csv` holds the display names, IMD/non-IMD group, cite keys and case/control counts. These counts match `GWAS_study_info.csv`.
- The original source of the GWAS files (GWAS Catalog / FinnGen / OpenTargets) is described only by the format sniffing in `nf_ldsc_pipeline/bin/run_munge_sumstats.py:4-20`. The per-trait source is NOT FOUND.

### 1c. Perturb-seq

| Item | Value | Source |
|---|---|---|
| h5ad | `{workspace}/data/GWCD4i.DE_stats.h5ad` (on CSD3; not stored locally) | `nf_ldsc_pipeline/nextflow.config:69` |
| Conditions | `Rest`, `Stim8hr`, `Stim48hr` (obs `culture_condition`) | `nextflow.config:7`; `extract_de_results.py:87` |
| obs fields used (filters) | `ontarget_effect_category` (== "on-target KD"), `ontarget_significant`, `n_total_de_genes`, `n_cells_target`, `culture_condition`, `target_contrast_gene_name`, `target_contrast` | `nf_ldsc_pipeline/bin/extract_de_results.py:77-93` |
| obs fields copied to DE table | `target_contrast`, `target_contrast_gene_name`, `culture_condition`, `ontarget_effect_size`, `target_baseMean`, `n_total_de_genes`, `n_cells_target` | `extract_de_results.py:111-123` |
| var fields | `gene_ids`, `gene_name` | `extract_de_results.py:125-127` |
| Layers used | `adj_p_value`, `zscore` (edge filters); `baseMean`, `lfcSE`, `log_fc` (copied) | `extract_de_results.py:132-150` |
| Layer used for matching expression | `layers/baseMean`: per gene × condition, the median over all contrasts in that condition (unfiltered; 11,287 / 11,415 / 11,281 contrasts) | `nf_ldsc_permutation/bin/build_screen_expression.py:45-71` (median `:64`); `data/screen_expression.tsv` `n_contrasts` column |
| Local proxy for obs | `data/DE_stats.suppl_table.csv`: 33,983 contrasts, 11,526 unique targets (Rest 11,287; Stim8hr 11,415; Stim48hr 11,281). It has **no** `ontarget_effect_category` column | computed from the file |
| Number of perturbed genes in the screen | NOT FOUND locally (h5ad not available). The suppl table has 11,526 targets with a DE contrast | — |

---

## 2. Perturbation–response graph

### 2a. Effective-knockdown filters (`EXTRACT_DE`, `nf_ldsc_pipeline/bin/extract_de_results.py`)

| Filter | Value used | All places set | Source |
|---|---|---|---|
| On-target category | `ontarget_effect_category == "on-target KD"` | config `on_target=true` (`nextflow.config:14`) → `--on-target` (`prepare.nf:18`); script default True (`extract_de_results.py:65-70`) | `extract_de_results.py:77` |
| On-target significance | `ontarget_significant == True` (same switch) | same | `extract_de_results.py:79` |
| Min cells | `n_cells_target >= 50` | config 50 (`nextflow.config:13`, used); script default 50 (`:51-56`) | `extract_de_results.py:83`; folder `_cells50_` |
| Min DEGs, base design | `n_total_de_genes >= 0` (no filter) | config `min_de_genes=0` (`nextflow.config:10`, used for deg0); **script default 75** (`extract_de_results.py:24-30`, overridden) | `extract_de_results.py:82`; folder `deg0_` |
| Min DEGs, sensitivity | `n_total_de_genes >= 75`: 895 / 970 / 939 knockdowns with ≥1 edge (Rest / 8h / 48h; min `n_total_de_genes` in table = 75) | `--min_de_genes 75` (`CSD3_RUNBOOK.md:73,85`). **The deg75 folder was not produced by this pipeline**; see §Mismatches A1 | `results/ldsc/deg75_…/DE_results.csv` (computed) |
| Population passing the on-target and cells filters (= population ranked for hubs) | ≈ 6,838 / 7,112 / 7,156 (from suppl table; `ontarget_significant` & cells ≥ 50) | — | computed from `data/DE_stats.suppl_table.csv`; consistent with hub counts (342 = 5 % of 6,838) |
| Knockdowns with ≥1 edge in DE table (deg0) | 4,783 / 5,090 / 5,109 | — | `results/ldsc/deg0_…/DE_results.csv` (distinct `cis_ensg`) |
| Knockdowns with ≥1 edge after \|logFC\| ≥ 0.5 (= "regulator universe") | 4,458 / 4,645 / 4,598 | — | same file, computed; `figures/deg0/data/overview_numbers.csv` |

### 2b. Edge filters

| Filter | Value | Applied by | Source |
|---|---|---|---|
| padj | `adj_p_value < 0.05` (strict) | `extract_de_results.py` | config `padj` (`nextflow.config:17`) → `--padj-threshold` (`prepare.nf:23`); script default 0.05 (`:23`); applied `:132` |
| \|z\| | `~(|zscore| < 2.0)`, i.e. \|z\| ≥ 2 **and NaN z kept** | `extract_de_results.py` | config `min_abs_z` (`nextflow.config:18`) → `--z-thresh` (`prepare.nf:24`); default 2.0 (`:58-63`); applied `:133`. Not binding in practice: min \|z\| in every DE table is 2.26, and there are 0 NaN z |
| \|logFC\| | `|logFC| >= 0.5` | `make_gene_sets_coloc.py` (**not** in the DE table) | config `min_abs_logfc` (`nextflow.config:19`) → `--min-abs-logfc` (`prepare.nf:57`); **script default 0.0** (`make_gene_sets_coloc.py:53-61`, overridden); applied `:84-90`. Same filter in `matching.py:54-55` (default 0.5 in `make_permutation_gene_sets.py:73`) and `vis/common.py:262` |
| Self-edges | `cis_ensg != trans_ensg` dropped | (1) `extract_de_results.py:164`; (2) again in `make_gene_sets_coloc.py:117,130`; (3) `matching.py:56` | as cited |
| Edge direction | `cis_ensg` = knocked-down gene (regulator side), `trans_ensg` = responding gene | `extract_de_results.py:153-161` | — |
| Hub exclusion (variants `hub0.xx_`) | drop obs with `n_total_de_genes >` per-condition q-quantile before building edges | `extract_de_results.py:104` | §6 |

---

## 3. Gene sets

| Item | Value | Source |
|---|---|---|
| Anchors (`H4_genes`) | Unique CD4 H4 > 0.8 genes of the trait (identical in every condition) | `bin/make_gene_sets_coloc.py:157` |
| Regulators (`regulators_H4`) | Knockdowns (`cis_ensg`) with an edge into ≥ `min_reg_k` = **1** distinct anchor in that condition, excluding self-edges | `make_gene_sets_coloc.py:112-123,151`; `min_reg_k=1` `nextflow.config:20`; script default 1 (`:37-44`); folder `_k1-1_` |
| Targets (`targets_H4`) | Responding genes (`trans_ensg`) hit by ≥ `min_tgt_k` = **1** distinct anchor knockdown in that condition, excluding self-edges | `make_gene_sets_coloc.py:125-136,154`; `min_tgt_k=1` `nextflow.config:21`; default 1 (`:45-52`) |
| Regulator can be an anchor? | Yes. An anchor knockdown that changes another anchor enters the regulator set | follows from `:115-118` (no anchor exclusion) |
| Empty sets (main pipeline) | File written with 0 lines (`make_gene_sets_coloc.py:179-184`). In LDSC_CHAIN, `make_annot` gives an all-zero column → dropped by `combine_annots.py` (< 1,000 SNPs). If **all** sets are dropped, the script exits ("refusing to write") → chain exit 3 → `errorStrategy ignore`: no files published | `combine_annots.py:98-102`; `ldsc_chain.nf:17-18,53` |
| Empty sets (permutation) | `fname.write_text("")`, then the same low-SNP drop | `make_permutation_gene_sets.py:45-49` |
| Empty sets in figures/stats | status `empty set` (n_genes = 0); excluded from BH | `vis/heritability/01_collect_results.py:161-162`; `hcommon.py:34` |
| Gene coordinates, GRCh37 | `data/gene_coord.txt` (57,736 genes) from Ensembl **GRCh37 release 75** GTF, `feature == gene`, chr 1–22, X, Y; START/END = gene body | `nextflow.config:75`; builder `~/PhD/perturb_heritability_model/4_create_gene_coord_file.py:17-21,43,67-69` |
| Gene coordinates, GRCh38 | `data/gene_coord_hg38.txt` (78,654 genes) from Ensembl **GRCh38 release 115** GTF | same `:17-21` |
| Protein-coding coords (permutation unmeasured pool only) | `gene_coord_protein_coding.txt` (20,314) / `_hg38.txt` (20,084); `gene_biotype == protein_coding` | `nf_ldsc_permutation/nextflow.config:27-28`; builder `:54-55` |
| Which coordinate file per trait | By GWAS `build` column (GRCh38: AITD, T1D) | `refs.nf:15` |
| Window | `--windowsize 10000` passed to LDSC `make_annot.py` (±10 kb either side of the gene body) | `nextflow.config:26` → `ldsc_chain.nf:42`; folder `_w10000_` |
| Hub annotation sets | §6d | — |

---

## 4. S-LDSC

### 4a. Software and references

| Item | Value | Source |
|---|---|---|
| LDSC version | "Version 3.0.1" (Python-3 fork `boris-vasilev/ldsc`, branch `ldsc39`) at `/app/ldsc` in container `ldsc39_env.sif` | LDSC log masthead (e.g. `results/ldsc/deg0_…/ldsc_results/AITD_…/Rest_combined.log:3`); `nextflow.config:66,95`; `.gitmodules`; local copy `~/PhD/perturb_heritability_model/ldsc/ldsc.py:29` (commit `0a6c1f7`). The submodule `containers/ldsc` is **not checked out** in this repo, so the container commit is NOT FOUND |
| LDSC Python env | Python 3.9, numpy 1.21.5, pandas 1.3.3, scipy 1.7.3, bitarray 2, polars/pyarrow unpinned | `~/PhD/perturb_heritability_model/ldsc/environment3.yml` (copied by `containers/ldsc39.def:5`) |
| baselineLD | **v2.2**, 97 annotations (count of `L2_0` categories in every log) | `nextflow.config:80-82`; logs "Categories:" line |
| Reference panel | 1000 Genomes Phase 3 plink: EUR GRCh37 `1000G.EUR.QC`, EUR GRCh38 `1000G.EUR.hg38`, EAS GRCh37 `1000G.EAS.QC` | `nextflow.config:77-79` |
| HapMap3 SNP list (`--print-snps` for `--l2`) | EUR: `data/hm3_no_MHC.list.txt` (used for both GRCh37 and GRCh38 EUR); EAS: `data/hm3_EAS_no_MHC.list.txt` | `nextflow.config:76`; `refs.nf:14`; `run_ldsc_l2.py:65` |
| Regression weights (`--w-ld-chr`) | `1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC.` (EUR 37 / EUR 38); `weights.EAS.hm3_noMHC.` (EAS) | `nextflow.config:83-85`; log Call block |
| frq files (`--frqfile-chr`) | Same prefix as the plink panel (`1000G.EUR.QC.`, `1000G.EUR.hg38.`, `1000G.EAS.QC.`) | `nextflow.config:86-88`; log Call block |
| No EAS GRCh38 panel | Not defined (no EAS trait is GRCh38) | `nextflow.config:77-88` |

### 4b. Exact commands

| Step | Flags | Source |
|---|---|---|
| `make_annot.py` (per chr 1–22) | `--gene-set-file <set> --gene-coord-file <coord> --windowsize 10000 --bimfile <panel>.{chr}.bim --annot-file annot/<cond>_<annot>.{chr}.annot.gz` | `bin/run_make_annot.py:58-68`; `ldsc_chain.nf:39-45` |
| `ldsc.py --l2` (per chr) | `--l2 --bfile <panel>.{chr} --ld-wind-cm 1 --annot <prefix>.{chr}.annot --out <prefix>.{chr} --print-snps <hm3 list> --thin-annot` | `bin/run_ldsc_l2.py:57-68` |
| `ldsc.py --h2` | `--h2 <sumstats> --ref-ld-chr <baselineLD.>,<combined.> --w-ld-chr <weights.> --frqfile-chr <frq.> --overlap-annot --print-coefficients --print-cov --out <out>` (other flags at defaults: `--n-blocks 200`; `--chisq-max` = max(0.001·N_max, 80), e.g. AITD "Removed 0 SNPs with chi^2 > 755.4") | `ldsc_chain.nf:61-63`; log Call blocks; defaults `~/PhD/perturb_heritability_model/ldsc/ldsc.py:538,562`, `ldscore/sumstats.py:264-269` |
| Model | One joint fit per trait × condition: baselineLD v2.2 + anchors + regulators + targets (+ hub annotation(s) in hubannot runs) | `ldsc_chain.nf:33`; logs "Categories:" |
| Failure handling | `ldsc --h2 … || true`: a failed fit keeps only `.log` → status "run failed" | `ldsc_chain.nf:60-63`; `01_collect_results.py:130-131` |
| Retries | exit 137/140/143 → retry (max 2); exit 3 → ignore; else finish | `ldsc_chain.nf:18-19` |

### 4c. Annotation filters

| Item | Value | All places set | Source |
|---|---|---|---|
| Min SNPs per annotation | Total annotated SNPs over chr 1–22 ≥ **1,000** (counts SNPs in the panel `.bim`, not HapMap3) | config 1000 (`nextflow.config:27`, used); script default 1000 (`combine_annots.py:40-47`) | `combine_annots.py:70-75,84-88`; folder `_snp1000` |
| Min genes per annotation | ≥ **3** genes in the set file | config 3 (`nextflow.config:28`); **script default 0** (`combine_annots.py:55-62`). **Not in the folder name.** In the deg0 base run 52/53 `.combine.txt` files use the older format without gene counts, so this rule was absent for those fits (only OA Stim48hr was rerun with it). deg75 has no `.combine.txt`. In all outputs no fitted set has < 3 genes, so results are unaffected | `combine_annots.py:78-88`; survey of `results/ldsc/*/ldsc_results/*/*.combine.txt` |
| Dropped annotations | Removed from the combined annot before LD scores; the fit runs with the remaining sets. If only one survives, LDSC names it `L2_1`, and the name is recovered from `.combine.txt` `[KEEP]` (or `SINGLE_COLUMN` for old runs) | `combine_annots.py:84-120`; `01_collect_results.py:44-56,85-106`; `collect_permutation_ldsc.py:79-100` |
| Status labels | "dropped (< 1,000 SNPs)" vs "dropped (< 3 genes)": a set dropped while having ≥ min SNPs is attributed to the gene rule | `hcommon.py:35-49` |

### 4d. Munging (`run_munge_sumstats.py` → LDSC `munge_sumstats.py`)

| Item | Value | Source |
|---|---|---|
| Column mapping | Auto-detected per format: FinnGen (`rsids`, alt=A1, ref=A2, `pval`, `beta,0`); GWAS-Catalog old harmonised (`hm_rsid`, `hm_effect_allele`, `hm_other_allele`, `p_value`, `hm_beta,0` or `hm_odds_ratio,1`, with `--ignore` for duplicates); new harmonised/unharmonised (`rsid` else `variant_id`, `effect_allele`/`other_allele`, `p_value`, `beta,0` else `odds_ratio,1`) | `nf_ldsc_pipeline/bin/run_munge_sumstats.py:39-106` |
| `--merge-alleles` | **Not passed** (LDSC default None) | `run_munge_sumstats.py:127-139`; `munge_sumstats.py:462` |
| N handling | `--N` = `N` column of `GWAS_study_info.csv` (= cases + controls), plus `--N-cas`/`--N-con`. LDSC uses `--N` only when the file has no N column (`munge_sumstats.py:335-338`). Per-SNP N filter: N ≥ 90th percentile / 1.5 (LDSC default) | `run_munge_sumstats.py:123-139`; `~/PhD/perturb_heritability_model/ldsc/munge_sumstats.py:319,335-343` |
| INFO / MAF filters | LDSC defaults: INFO ≥ 0.9, MAF ≥ 0.01 (applied only if those columns are present) | `munge_sumstats.py:450,452` |
| χ² filter | None at munging. At `--h2`: χ² < max(0.001·N_max, 80) (LDSC default) | `ldscore/sumstats.py:264-269` |
| Which munging actually produced the sumstats | `MUNGE_SUMSTATS` uses `storeDir`, so pre-existing `data/sumstats/*.sumstats.gz` were reused. The deg75 logs read the same path from June 2026, before this pipeline existed. The older `~/PhD/perturb_heritability_model/3_create_sumstats.py` also passes `--N/--N-cas/--N-con` and no `--merge-alleles` (`:87-93`). Munge logs: NOT FOUND locally | `prepare.nf:62-65`; deg75 log Call block |

### 4e. Statistics in the collection scripts and BH families

| Item | Value | Source |
|---|---|---|
| Enrichment, SE, p | Read from the LDSC `.results` (`Enrichment`, `Enrichment_std_error`, `Enrichment_p`). LDSC's `Enrichment_p` is **two-sided** (t-test, 200 jackknife blocks); a signed enrichment z is back-computed with df = 200 | `01_collect_results.py:63,153-154,186-189` |
| τ* | τ* = τ · sd(a) · M / h²g, with sd(a) = √(p(1−p)) and p = `Prop._SNPs`. M/h²g = 1 / Σ_k τ_k·Prop._SNPs_k over all categories (h²g and M treated as fixed) | `01_collect_results.py:9-20,125,146-158` |
| SE(τ*) | SE(τ)·sd(a)·M/h²g | `01_collect_results.py:158` |
| τ* p | **One-sided**, H1: τ* > 0, p = Φ(−z) with z = `Coefficient_z-score`. Two-sided p is also kept (`_two_sided` columns) | `01_collect_results.py:159-160` |
| Significance | BH q < 0.05 **and** Prop._h2 ≥ 0 (negative Prop._h2 is never significant; none occurred in deg0) | `hcommon.py:29`; `01_collect_results.py:177,182-185`; `build/deg0_…/heritability/numbers_for_text.md` |
| BH families: Fig. 4, S5 (forest), S6/S7 (scatter) | Within one design, pooled over all traits × conditions: (i) **expanded** = regulators + targets (89 tests in deg0), (ii) **anchors** (45), (iii) **hubs** (hubannot runs only). Done separately for enrichment, τ* (one-sided) and τ* (two-sided) | `01_collect_results.py:171-185`; `build/deg0_…/heritability/numbers_for_text.md` |
| BH: hub-exclusion heritability (Fig. H2) | `add_fdr` run separately **within each variant** (0/1/5/10 %), same families as Fig. 4 | `vis/hub_exclusion/01_collect.py:147`; `figures/hub_exclusion/numbers_for_text.md` |
| BH: Δ vs 0 % (Fig. S-H2 delta) | Δ = variant − deg0, SE = √(SE²+SE²) (ignores covariance; "conservative"), two-sided normal p, BH within each variant per statistic | `vis/hub_exclusion/04_fig_h2_heritability.py:66-74`; `hxcommon.py:69` |
| BH: matched null | Not in the collector. BH within each statistic (enrichment, coefficient z) over the 10 regulator + target rows of one design | `vis/permutation/table_s_deg_filter.py:35-49,62-63` |
| BH: degree-aware overlap null | Within each variant, over 9 class × condition tests | `vis/hub_exclusion/01b_degree_null.py:129` |
| Multiple-testing for Fig. 5 / Table S matched null | None (empirical p shown) | `vis/permutation/table_s_matched_null.py`; `pcommon.py:158-179` |

---

## 5. Matched pseudo-anchor null

| Item | Value | All places set / source |
|---|---|---|
| Traits × conditions | AITD: Rest, Stim8hr, Stim48hr; ASTCO (childhood-onset asthma): Rest, Stim48hr (5 runs) | `nf_ldsc_permutation/nextflow.config:8-9`; `vis/permutation/pcommon.py:53-57` |
| Permutations | **200** per run (perm 1..200 + `real`); 200 completed in every run, 0 null fits dropped, 0 empty | config `n_perm=200` (`:10`); `permutation.nf:57-58`; `results/ldsc_permutation/*/summary_all.csv` (`n_perm_completed`, `n_null_dropped`, `n_null_empty`) |
| Seed | Base seed **42**. Stream per perm P and condition C: `np.random.default_rng([42 + P, Σ_i (i+1)·ord(C_i)])` | config `seed=42` (`:11`); script default 42 (`make_permutation_gene_sets.py:82`); `matching.py:244-248`; folder `_seed42` |
| Edges for degrees | Same edges as the gene sets: one condition, \|logFC\| ≥ 0.5, self-edges dropped, from the design's DE table | `matching.py:50-57,256` |
| Out-degree / in-degree | Out = number of distinct responders of a knockdown; in = number of distinct knockdowns changing a gene | `matching.py:60-66` |
| Degree bins | Zero bin + **4** quantile bins among non-zero pool values (out and in separately; edges fitted on the measured pool) | config `n_degree_bins=4` (`:15`); default 4 (`make_permutation_gene_sets.py:75`); `matching.py:99-110,129-130`; folder `_bins4-5` |
| Expression bins | **5** plain quantile bins of per-condition median screen baseMean over the measured pool (no log transform) | config `n_expr_bins=5` (`:16`); default 5 (`:76`); `matching.py:113-115,131`; `build_screen_expression.py:64` |
| Stratum | (out_bin, in_bin, expr_bin) | `matching.py:136-140` |
| Anchors with out-degree 0 (measured) | Draw from the exact stratum; if it is empty, from the nearest non-empty strata by L1 bin distance (ties pooled). No fallbacks occurred in deg0 | `matching.py:218-238`; `results/ldsc_permutation/deg0_…/matching_log_summary.csv` |
| Knocked-down anchors (out-degree > 0) | k-NN on raw out-degree: the **k = 20** nearest knocked-down pool genes (ties at the k-th distance kept) within the anchor's (in_bin, expr_bin) cell, widened by L1 bin distance until ≥ k are available. No relaxation occurred in deg0. Counts: AITD 17 / 19 / 15, ASTCO 10 / 10 | config `knn_k=20` (`:17`); default 20 (`:77-79`); `matching.py:177-195,212-217`; `matching_log_summary.csv` |
| Unmeasured anchors | Anchors without screen expression → drawn from genes that are also unmeasured, in the study's gene-coordinate file, not coloc genes, with the **same protein-coding status** (from `gene_coord_protein_coding[_hg38].txt`). AITD: 19 unmeasured; ASTCO: 6 | `matching.py:34-37,207-211,263-265`; `nf_ldsc_permutation/nextflow.config:27-28`; `matching_log_summary.csv` |
| Exclusion pool | All coloc genes for **any** trait in the coloc table (CD4, H4 > 0.8; all 25 `imd` values, 277 genes, not just the 18 traits) are removed from both pools | `make_permutation_gene_sets.py:98`; `matching.py:79-89,259-260` |
| Measured pool size | e.g. 10,095 (AITD Rest) | `…/permreal/gene_sets/AITD_…_Rest_matching.tsv` |
| Sampling | One pseudo-anchor per real anchor, iterating anchors in sorted order, **without replacement** | `matching.py:197-241` |
| Pseudo-set expansion | Same rules as the real sets (regulators k ≥ 1, targets k ≥ 1) on the same edges; fitted with the same LDSC_CHAIN | `matching.py:273-284`; `make_permutation_gene_sets.py:118-124`; `nf_ldsc_permutation/main.nf:60` |
| Statistics compared | `Enrichment` and `Coefficient_z-score` (τ z, not τ*) | `collect_permutation_ldsc.py:49` |
| Empirical p | (1 + #{null ≥ obs}) / (N + 1), with N = non-missing nulls; one-sided (upper); minimum 1/201 = 0.004975 | `collect_permutation_ldsc.py:146-150`; same in `pcommon.py:113-115` |
| z vs null | (obs − null mean) / null SD (ddof = 1); descriptive | `collect_permutation_ldsc.py:184-196` |
| q | BH within each statistic over 10 expanded-set rows (5 runs × regulators/targets) per design; minimum q = 10 × 0.004975 = 0.0498 | `table_s_deg_filter.py:35-49,62-63` |
| Pooled mean z | Mean over the 2 traits of per-set z; descriptive, no p | `collect_permutation_ldsc.py:204-221` |
| Recovery (Fig. 5C) | \|perm set ∩ real set\| / \|real set\| per perm, at Rest; median and 2.5–97.5 % over 200 perms | `vis/permutation/pcommon.py:135-155`; `fig_5_matched_null.py:124-130` |
| Reference check of real sets | Optional `--reference-dir`, off by default (`reference_gene_sets = null`) | `nf_ldsc_permutation/nextflow.config:20`; `make_permutation_gene_sets.py:140-151` |
| Hub annotation in permutations | Not allowed (error) | `nf_ldsc_permutation/main.nf:30` |

---

## 6. Hubs

### 6a. Hub definition (one function for the pipeline and the figures)

| Item | Value | Source |
|---|---|---|
| Statistic | `n_total_de_genes` from the h5ad obs (Zhu et al.'s per-perturbation DEG count). It is **not** the out-degree in the filtered graph | `nf_ldsc_pipeline/bin/hubs.py:7-15`; `extract_de_results.py:86` |
| Population ranked | Obs passing on-target KD + significant + `n_cells ≥ 50` + `n_total_de_genes ≥ min_de_genes` (0 in deg0), **before** any edge filter. Zero-DEG perturbations are included (≈ 6,838 / 7,112 / 7,156 per condition) | `extract_de_results.py:76-83,90-104`; `main.nf:19-20` |
| Per-condition | Yes, the quantile is computed within each `culture_condition` | `hubs.py:12-14` |
| Quantile | `np.quantile(n, q)` with numpy's default linear interpolation | `hubs.py:14` |
| > vs ≥ | Hub iff `n_total_de_genes > cutoff` (strict). Ties at the cutoff are **not** hubs | `hubs.py:15` |
| Cutoffs (DEGs) | q 0.99: Rest 1355, 8h 1996, 48h 1566; q 0.95: 374 / 479 / 426; q 0.90: 130 / 152 / 131 (implied intervals in `ov_hub_cutoffs.csv`) | `vis/hub_exclusion/hxcommon.py:54-58`; `figures/hub_exclusion/data/ov_hub_cutoffs.csv` |
| Hub counts | q 0.99: 69 / 72 / 71; q 0.95: 342 / 356 / 358; q 0.90: 684 / 710 / 714 (all have ≥ 1 edge) | `ov_hub_cutoffs.csv`; `results/ldsc/*hubannot*/hubs.csv` |
| Hubs as a share of the graph's knockdowns | q 0.90 removes 15.3–15.5 % of the 4,458 / 4,645 / 4,598 knockdowns with ≥ 1 edge; q 0.95 removes 7.7–7.8 %; q 0.99 removes 1.5–1.6 % | `figures/hub_exclusion/numbers_for_text.md` ("all perturbations" column) |

### 6b. Exclusion variants and random comparator

| Item | Value | Source |
|---|---|---|
| Thresholds | `max_degs_quantile` = 0.99 / 0.95 / 0.90 ("1 / 5 / 10 % removed"); default 1 = keep all | `nextflow.config:11`; `extract_de_results.py:32-38,104`; folders `hub0.99_`, `hub0.95_`, `hub0.90_` (`refs.nf:37`) |
| Hub list used by the overlap and recovery figure | `results/hub_lists/hub_lists/hubs_0.90-0.95-0.99.csv` (written on CSD3 by `extract_de_results.py --hub-list-quantile`). Checked equal to the hubannot `hubs.csv` (0.95, 0.99) and to the knockdowns missing from `hub0.90` DE_results | `vis/hub_exclusion/ov_common.py:3-8,38,78-83`; `figures/hub_exclusion/data/ov_checks.csv` |
| Hub list used by the heritability figure scripts | Recomputed from `DE_stats.suppl_table.csv` with hard-coded integer cutoffs (`HUB_CUTOFF`); this reproduces every published gene set (648/648) | `hxcommon.py:7-19,54-58,96-119`; `numbers_for_text.md` "Hub list" |
| Effect on graph | All rows with that `cis_ensg` in that condition are removed; the gene can still appear as a responder | `ov_common.py:10-11`; `extract_de_results.py:104` |
| Random comparator: number of repeats | **50** | `ov_common.py:46` |
| Random comparator: seed | `np.random.default_rng([42, pct, condition_index, repeat])` | `ov_common.py:47,172` |
| Random comparator: pool and size | Remove as many knockdowns as there are hubs with ≥ 1 edge, uniformly without replacement, from knockdowns with **≥ 1 row in deg0 `DE_results.csv`** (4,783 / 5,090 / 5,109, i.e. before the \|logFC\| filter) | `ov_common.py:119-124,155-173` |
| Random comparator: band | 2.5–97.5 % over the 50 repeats | `ov_03_recovery.py:14-19,77-80`; `ov_1b_summary.csv` |
| Random comparator for heritability | None. LDSC was not refitted on random removals | no such results folder |
| Pair classes / related pairs (chapter figure, `ov_*`) | Related = same-study families {IBD, CD, UC}, {RA EAS, RA EUR}, {ASTCO, ASTAO} → 5 IMD pairs excluded, 61 IMD–IMD pairs | `ov_common.py:53-61`; `ov_1b_summary.csv` (`n_pairs`) |
| Pair classes (`hxcommon`, numbers_for_text, 01b) | Related = 4 pairs (ASTCO–ASTAO, RA1–RA2, IBD–CD, IBD–UC; CD–UC **not** excluded) → 62 IMD–IMD pairs | `hxcommon.py:68,166-173` |
| Jaccard with empty sets (`ov_01`) | Pairs where one set is empty count as J = 0; only both-empty pairs are skipped | `vis/hub_exclusion/ov_01_overlap.py:52-56` |
| Size-only expected Jaccard | E = (ab/N)/(a + b − ab/N), N = regulator universe of the (hub-filtered) graph; pairs with an empty set excluded | `vis/04_jaccard_heatmaps.py:12-17,70-73` |
| Degree-aware expected Jaccard | 20 quantile bins of log out-degree (merged until counts fit), same count per bin per trait, B = 1,000 draws, seed `42 + 10·variant_index + condition_index`; one-sided p = (1 + #null ≥ obs)/(B + 1) | `vis/hub_exclusion/01b_degree_null.py:1-22,34-35,42,101,129` |
| Regulator-set size % | Chapter figure (`ov_1c`): denominator = knockdowns with ≥ 1 DE row (4,783 / …) → 3.44 / 4.60 / 3.99 % at 0 %. `numbers_for_text` / Fig. 2.2: denominator = knockdowns with ≥ 1 edge after \|logFC\| filter (4,458 / …) → 3.69 / 5.04 / 4.44 % | `ov_01_overlap.py:49,66-70`; `figures/hub_exclusion/data/ov_1c_summary.csv`; `vis/05_perturbation_graph.py:359`; `vis/common.py:299-307` |

### 6c. Pseudo-anchor recovery after hub removal

| Item | Value | Source |
|---|---|---|
| Pseudo-anchor sets | All 18 traits × 3 conditions × 200 perms (10,800 runs), generated **locally** by calling `make_permutation_gene_sets.py` with deg0 DE table, `data/screen_expression.tsv`, H4 0.8, \|logFC\| 0.5, k 1-1, bins 4/5, k-NN 20, seed 42. Perms 1–5 of AITD/ASTCO are identical to the CSD3 permutation run | `vis/hub_exclusion/ov_02_pseudo_sets.py:1-17,35,67-79,92-105`; `figures/hub_exclusion/data/ov_pseudo_generation.csv`, `ov_pseudo_reference_check.csv` |
| Output folder | `results/pseudo_anchor_sets/deg0_…/` (`results/pseudo_anchor_sets_csd3/…seed42` also exists but is not read by any script found) | `ov_common.py:39` |
| Calculation | Pseudo-anchors are **not** redrawn after removal. Each real and pseudo regulator set is expanded on the full deg0 graph, then the removed knockdowns are subtracted. Recovery = \|pseudo ∩ real\| / \|real\| after removal; real sets that are empty after removal give no value | `ov_03_recovery.py:5-13,50-61`; `ov_common.py:134-141` |
| Summaries | Per trait: median (2.5–97.5 %) over 200 perms. Per group: median over traits of the per-trait medians. Random: per repeat, median over perms → median over traits → median and 2.5–97.5 % over 50 repeats | `ov_03_recovery.py:14-19,62-93` |
| Check | At 0 %, recovery equals Fig. 5C draw by draw (AITD/ASTCO, all conditions) | `figures/hub_exclusion/data/ov_2_checks.csv` |

### 6d. Hub annotations (conditioning on hubs)

| Item | Value | Source |
|---|---|---|
| Single | `hub_annot_quantile = 0.95` → one annotation `hubs` = perturbations with `n_total_de_genes` > per-condition 0.95 quantile (342 / 356 / 358 genes). The set is the same for every trait; it is not restricted to regulators or to the trait | `main.nf:13,37`; `prepare.nf:19-20`; `extract_de_results.py:92-101`; `make_gene_sets_coloc.py:159-163`; `refs.nf:29-32`; `results/ldsc/deg0_…_hubannot0.95/hubs.csv` |
| Nested | `hub_annot_quantile = 0.95,0.975,0.99` → three annotations `hubs_q0.95` (342 / 356 / 358), `hubs_q0.975` (171 / 178 / 179), `hubs_q0.99` (69 / 72 / 71), each a superset of the next, all in one fit | `refs.nf:24-32`; `main.nf:25-29`; `results/ldsc/deg0_…_hubannot0.95-0.975-0.99/hubs.csv` |
| Restrictions | Not combinable with `--de_results` or with hub exclusion (q < 1); quantiles must be in (0, 1) and strictly increasing | `nf_ldsc_pipeline/main.nf:21-29` |
| Base design | deg0 (no DEG filter, no exclusion) | folder names |
| Summary (supp. Fig. hub_annotation) | Per trait: mean regulator τ* over the conditions fitted in **all three** models (so SLE uses Rest + Stim48hr only); thick line = median over IMDs / controls | `vis/hub_exclusion/fig_h3_hub_annotation.py:12-16,53-54,113-126`; `figures/hub_exclusion/data/h3a_tau_star_by_model.csv` |

---

## 7. Software

| Item | Value | Source |
|---|---|---|
| Nextflow (local) | 26.10.5 build 14654 | `nextflow -version` (run 2026-11-26) |
| Nextflow (lock) | `nextflow` PyPI package 26.10.5; the driver runs `uv run nextflow` | `uv.lock`; `nf_ldsc_pipeline/run_driver.sbatch:21`; `nf_ldsc_permutation/run_driver.sbatch:20` |
| Nextflow minimum | ≥ 24.04 | `nf_ldsc_pipeline/nextflow.config:2`; `CSD3_RUNBOOK.md:16` |
| Nextflow version on CSD3 for the runs | NOT FOUND (no `.nextflow.log`) | — |
| Python, figure environment | CPython 3.14.7, uv 0.12.3 (`.venv`); `pyproject.toml` requires ≥ 3.11; `uv.lock` requires ≥ 3.14 | `.venv/pyvenv.cfg`; `pyproject.toml:4`; `uv.lock` |
| Key packages (`uv.lock`) | numpy 2.5.4, pandas 3.1.1, polars 2.1.0, scipy 1.18.1, statsmodels 0.15.0, matplotlib 3.11.2, seaborn 0.13.2, scanpy 1.12.5, anndata 0.13.4, h5py 3.16.0, pyarrow 26.0.1, networkx 3.7, igraph 1.0.0, leidenalg 0.12.0, snakemake 9.27.1 | `uv.lock` |
| Python, EXTRACT_DE / MAKE_GENE_SETS / MUNGE container | `extract_de_env.sif`: Python 3.12, scanpy == 1.10.3; anndata, h5py, polars, numpy, pandas, pyarrow unpinned (exact versions NOT FOUND) | `containers/extract_de.def:2,6-8`; `nextflow.config:97-99` |
| Python, LDSC_CHAIN (incl. permutation gene sets) | `ldsc39_env.sif`: Python 3.9 (numpy 1.21.5, pandas 1.3.3, scipy 1.7.3) | `environment3.yml` (see §4a); `nextflow.config:95`; `make_permutation_gene_sets.py:20` |
| Python, Stage-2 permutation env (deg75 null; `build_screen_expression.py` docstring) | Python 3.12; numpy 2.2.6, polars 1.31.0, pandas 2.3.1, scipy 1.16.0, h5py 3.14.0, matplotlib 3.10.3 | `permutation_analysis/.python-version`; `permutation_analysis/pyproject.toml`; `permutation_analysis/uv.lock` |
| R | Not used: no `.R` files in the repo (R 4.5.2 is installed locally) | `find . -name "*.R"`; `Rscript --version` |
| Executor | SLURM, partition `icelake`, account `MRC-BSU2-SL2-CPU`, Apptainer (`--fakeroot`, RDS binds) | `nextflow.config:92-94,102-106` |
| Resources | EXTRACT_DE 4 CPU / 64 GB / 2 h; MAKE_GENE_SETS 1 / 8 GB / 30 min; MUNGE 1 / 8 GB / 30 min; LDSC_CHAIN 8 CPU (`chain_cpus`) / 16 GB / 90 min, node-local scratch; BUILD_EXPRESSION 32 GB; PERM_GENE_SETS 16 GB / 2 h | `nextflow.config:34,41-44,96`; `nf_ldsc_permutation/nextflow.config:35-37` |
| Scheduler etiquette | queueSize 40, pollInterval 30 s, queueStatInterval 3 min, submitRateLimit 60/min | `nextflow.config:110-116` |
| Thread env | OMP/OPENBLAS/MKL/NUMEXPR threads = 1; `LC_ALL=C.UTF-8` (for "Pardiñas") | `nextflow.config:47-55` |
| Driver jobs | 1 CPU, 8 GB; 24 h (main) / 12 h (permutation) | `run_driver.sbatch` (both) |
| LD scores kept | main: yes (`keep_ld=true`); permutation: no | `nextflow.config:33`; `nf_ldsc_permutation/nextflow.config:30` |

---

## 8. Run inventory (results folders used for chapter figures)

Folder-name fields (`refs.nf:35-42`): `[hub<q>_]deg<min_de_genes>_cells<min_cells>_ot<on_target>_p<padj>_z<min_abs_z>_lfc<min_abs_logfc>_h4<h4>_k<min_reg_k>-<min_tgt_k>_w<window>_snp<min_snps>[_hubannot<q…>]`. Permutation tag adds `_bins<deg>-<expr>_knn<k>_seed<seed>` (`nf_ldsc_permutation/main.nf:15-16`). **Not encoded:** `min_genes_per_annot` (3), `cell_type` (CD4), `conditions`, LD references.

| Folder | Parameters encoded | Matches config? | Produced by | Feeds |
|---|---|---|---|---|
| `results/ldsc/deg0_cells50_ot1_p0.05_z2.0_lfc0.5_h40.8_k1-1_w10000_snp1000` | no DEG filter; cells ≥ 50; on-target on; padj < 0.05; \|z\| ≥ 2; \|logFC\| ≥ 0.5; H4 > 0.8; k 1-1; ±10 kb; ≥ 1,000 SNPs | Yes (config defaults) | Nextflow main pipeline, logs dated 4 Nov 2026. Most `.combine.txt` predate `--min-genes` (§4c) | Table 2.1, Figs 2.1, 2.2, 2.6A / regulator overlap, S2–S4, Fig. 4 (heritability dot plot), S5–S7 (`figures/deg0/INDEX.md`); 0 % arm of the hub figures |
| `results/ldsc/deg75_cells50_…_snp1000` | as above with DEG ≥ 75 | Name yes; **content from the old pipeline** | Old Snakemake run `data/sensitivity/thr0.5` (log `--out …/sensitivity/thr0.5/…`, 24 Jun 2026), using `DE_results_strong.csv`; no `.combine.txt` | `figures/deg75/*` (sensitivity), `figures/comparison/*` |
| `results/ldsc/hub0.99_deg0_…` / `hub0.95_deg0_…` / `hub0.90_deg0_…` | deg0 + hub exclusion at q 0.99 / 0.95 / 0.90 | Yes (`--max_degs_quantile`) | Nextflow, logs 6–7 Nov 2026 | Fig. hub_exclusion heritability (`figures/hub_exclusion/main/fig_h2_heritability.pdf`), S-H2 |
| `results/ldsc/deg0_…_snp1000_hubannot0.95` | deg0 + single hub annotation (top 5 %) | Yes | Nextflow, 9 Nov 2026. `hubs.csv` has no `quantile` column (older single-quantile writer) | Supp. Fig. hub_annotation (`fig_h3_hub_annotation.pdf`) |
| `results/ldsc/deg0_…_snp1000_hubannot0.95-0.975-0.99` | deg0 + nested hub annotations | Yes | Nextflow, 9 Nov 2026 | Supp. Fig. hub_annotation; source of the 0.975 hub list |
| `results/ldsc_permutation/deg0_…_bins4-5_knn20_seed42` | deg0 edges; 4 degree / 5 expression bins; k-NN 20; seed 42 | Yes (n_perm = 200 not in name; 201 perm dirs per trait) | Nextflow permutation wrapper (no driver log; `.combine.txt` without gene counts) | Fig. 5 / matched_null, Table S matched null, S null histograms; reference for `ov_*` and Fig. hub_annotation D |
| `results/ldsc_permutation/deg75_…_bins4-5_knn20_seed42` | deg75 edges, same matching | Name yes; **content from Stage 2 Snakemake** | `driver_39513711.log` (Snakemake, `perturb_heritability_null_v2`, 1,004 `perm_chain` jobs, 28 Oct 2026); LDSC logs `--out …/data/permutations/heritability/…` | `figures/deg75/permutation/*`; `figures/comparison/table_s_deg_filter`, `fig_s_deg_filter` |
| `results/hub_lists/hub_lists/hubs_0.90-0.95-0.99.csv` | hub lists for q 0.90/0.95/0.99 | — | `extract_de_results.py` on CSD3 (per `ov_common.py:3-5`) | Fig. hub_exclusion overlap (`figures/hub_exclusion/fig_h1_overlap.pdf`), fig_h3 |
| `results/pseudo_anchor_sets/deg0_…` | 18 traits × 3 conditions × 200 pseudo-anchor gene sets | — | `vis/hub_exclusion/ov_02_pseudo_sets.py`, run locally | Overlap figure panel D (recovery) |
| `results/pseudo_anchor_sets_csd3/deg0_…_seed42` | — | — | NOT FOUND (no script reads it) | not used |

Which figure the chapter includes, per path in `report/ch2.tex`: `figures/ch2/main/hub_exclusion/overlap.pdf` (`:133`) corresponds to `figures/hub_exclusion/fig_h1_overlap.pdf` (ov pipeline, 12 Nov). `…/hub_exclusion/heritability.pdf` (`:147`) corresponds to `figures/hub_exclusion/main/fig_h2_heritability.pdf`. `…/supp/hub_exclusion/hub_annotation.pdf` (`:242`) corresponds to `figures/hub_exclusion/fig_h3_hub_annotation.pdf`. The `figures/ch2/` copy step is NOT FOUND in this repo.

---

## 9. Missing or failed fits

Statuses as assigned by `vis/heritability/01_collect_results.py:109-168`; evidence from `results/ldsc/*/ldsc_results/<study>/<cond>_combined.{log,combine.txt}`.

| Trait × condition × variant | What is missing | Why (evidence) |
|---|---|---|
| SCZ_Pardiñas, all 3 conditions, **every** variant (deg0, deg75, hub0.99/0.95/0.90, both hubannot) | Whole fit (`.log` only) | LDSC error: `ValueError: After merging with reference panel LD, 0 SNPs remain.` (traceback in `ldscore/sumstats.py:229` `_merge_and_log`). Summary statistics for 6,500,474 SNPs were read, then 0 matched the 1,190,321 baselineLD SNPs. Root cause (e.g. the SNP ID column in the munged file): NOT FOUND (munge log not available). `CSD3_RUNBOOK.md:61` lists this as the expected outcome |
| ADFH (ALZ proxy) Stim8hr, deg0 and hub0.99/0.95/0.90 | No files (task ignored) | All sets under the filters: regulators 615 SNPs (5 genes), targets 0 (empty), anchors 392 SNPs (3 genes) → `combine_annots` refuses → exit 3 → `ignore` (`ldsc_chain.nf:17-18,53`). Counts are from the hubannot `.combine.txt`, where the hub set survived |
| ADFH Rest, deg0 | Regulators and anchors dropped (target-only fit) | regulators 645 SNPs, anchors 392 SNPs < 1,000 |
| ADFH Stim48hr, deg0 | Regulators and anchors dropped | 269 / 392 SNPs |
| ADFH Rest & Stim8hr, deg75 | No files ("not run") | No log. Reason NOT FOUND (old Snakemake run). Targets are empty in both; regulator/anchor SNP counts unknown |
| ADFH anchors, every condition and variant | Dropped | 3 genes, 392 SNPs < 1,000 |
| OA_McDonald, all conditions | Anchors dropped (646 SNPs, 5 genes); targets dropped (Rest 273, 8h 175 SNPs; 48h **3,002 SNPs but 1 gene** → gene rule) | `.combine.txt` (deg0 OA Stim48hr is the only deg0 file in the new format) |
| AST_Sakaue (Asthma EAS), Rest & Stim8hr | Targets empty (0 genes) | `.combine.txt`; `numbers_for_text` |
| AST_Sakaue Stim48hr | Targets dropped (294 SNPs, 2 genes) | `.combine.txt` |
| IS_Sakaue Stim8hr / Stim48hr | Targets dropped (808 SNPs, 5 genes / 155 SNPs, 1 gene) | `.combine.txt` |
| UC_DeLange Stim48hr | Targets dropped (322 SNPs, 1 gene) | `.combine.txt` |
| **SLE_Bentham Stim8hr, `hubannot0.95` only** | No files at all (no `.log`, no `.combine.txt`) | The fit exists in deg0 and in the nested hubannot run. Exit 3 is implausible because the `hubs` set (356 genes) would pass. Reason NOT FOUND (no Nextflow log or work directory locally). As a result, Fig. hub_annotation averages SLE over Rest and Stim48hr only (`h3a_tau_star_by_model.csv`, `n_conditions=2`) |
| Hub-exclusion extra drops (regulators, from hub removal) | hub0.90: ADFH Rest/48h regs (0 genes), IS Rest/8h/48h regs (421/586/186 SNPs), RA_1 8h/48h targets (370/290 SNPs); hub0.95: ADFH Rest regs (415 SNPs, 1 gene), ADFH 48h regs (0), IS 8h/48h regs (898/504 SNPs), RA_1 8h targets (370); hub0.99: ADFH 48h regs (138 SNPs, 1 gene) | `.combine.txt` survey |
| deg75 empty targets (in addition to the above) | IS (all), OA (all), UC (all), T2D Rest, AST_Sakaue 48h, ADFH Rest/8h | `build/deg75_…/heritability/heritability_long.csv` |
| Permutation runs | None missing: 200/200 nulls + real for all 5 runs, in both designs | `summary_all.csv` |
| deg0 totals | 134 fitted / 162 cells: 13 dropped (< 1,000 SNPs), 1 dropped (< 3 genes), 9 run failed (SCZ), 3 empty, 2 not run (ADFH 8h) | `build/deg0_…/heritability/heritability_long.csv` |
| Data caveat (not a failure) | T1D_Robertson has only **65,762** regression SNPs (571,280 read), against ~1.0–1.19 M for every other trait | deg0 `T1D_…/Rest_combined.log` |

---

## Mismatches

### A. Configs, scripts and folder names

1. **deg75 results are not from the Nextflow pipeline the folder name implies.** `results/ldsc/deg75_…` contains the June 2026 Snakemake `data/sensitivity/thr0.5` outputs (log `--out /…/perturb_heritability_model/data/sensitivity/thr0.5/…`, built from `DE_results_strong.csv`, no `.combine.txt`). `results/ldsc_permutation/deg75_…` is the Stage-2 Snakemake `perturb_heritability_null_v2` run (`driver_39513711.log`; LDSC `--out …/data/permutations/heritability/…`). `CSD3_RUNBOOK.md:79` says `--min_de_genes 75` "only names the output folder after the table's filters".
2. **Script defaults differ from the config, so runs depend on the config overrides:** `extract_de_results.py --min-degs` default 75 vs config 0 (`:27` vs `nextflow.config:10`); `make_gene_sets_coloc.py --h4-threshold` default 0.5 vs 0.8 (`:35` vs `:25`); `--min-abs-logfc` default 0.0 vs 0.5 (`:56` vs `:19`); `combine_annots.py --min-genes` default 0 vs 3 (`:57` vs `:28`).
3. **`min_genes_per_annot = 3` is not in the variant name**, and the deg0 base run (52/53 `.combine.txt`) and the deg0 permutation run were made before the gene rule existed. No fitted set has < 3 genes, so estimates are unaffected, but the folder name does not identify the code version.
4. **Two hub-list implementations for the same figures.** `hxcommon.py` (heritability Fig. H2, `numbers_for_text`) uses hard-coded cutoffs recomputed from `DE_stats.suppl_table.csv`. `ov_common.py` (overlap figure) reads `hubs_0.90-0.95-0.99.csv` from CSD3. The suppl-table population differs from the h5ad at q 0.90 (`ov_hub_crosscheck.csv`: PNPT1 / B4GALT7 in Rest, PGS1 / ZNF274 in Stim8hr, NSUN6 in Stim48hr). Both reproduce the published gene sets.
5. **Two definitions of "related GWAS" pairs**: `ov_common.py:53-55` (5 pairs, incl. CD–UC → 61 IMD–IMD pairs) vs `hxcommon.py:68` (4 pairs → 62). The chapter overlap figure uses the first; `figures/hub_exclusion/numbers_for_text.md` and the degree-aware null use the second.
6. **Two regulator-universe denominators**: 4,783 / 5,090 / 5,109 (any DE row; `ov_common.knockdowns`, used for the random-removal pool and the overlap figure's set-size %) vs 4,458 / 4,645 / 4,598 (≥ 1 edge after \|logFC\| ≥ 0.5; Fig. 2.2 and `numbers_for_text`).
7. **Stale index**: `figures/hub_exclusion/INDEX.md` lists `main/fig_h1_overlap.pdf` from `02_fig_h1_overlap.py`. That file no longer exists; the current figure is `figures/hub_exclusion/fig_h1_overlap.pdf` from `ov_fig_h1_overlap.py`, written outside `00_build.py`.
8. **`figures/deg0/INDEX.md:3` describes deg0 as "strong perturbations only"**, which is wrong for deg0 (no DEG filter). Text copied from the deg75 header.
9. **`vis/common.py:35` defaults to deg75**, but the chapter uses deg0. `00_build_all.py` docstring step 3 also says `notes/NOTES_*.md` "describe the earlier deg75 design".
10. **`hubannot0.95/hubs.csv` has no `quantile` column**, unlike the nested run (older single-quantile writer; handled by `make_gene_sets_coloc.py:80-81`).
11. **`hxcommon.py:3-4` and the supp. hub_annotation caption call hubs "regulators by out-degree"**, but the statistic is `n_total_de_genes` (all DEGs from the screen's own DE calls), ranked over all on-target perturbations, including ones that are not regulators of any anchor.
12. **Containers/envs**: `containers/build_images.sh:1` builds `ldsc39_env.sif` from `ldsc.def`, but the repo file is `containers/ldsc39.def`. `containers/extract_de/pyproject.toml` requires Python ≥ 3.14, while `containers/extract_de.def:2` uses Python 3.12. `pyproject.toml` requires ≥ 3.11, while `uv.lock` records ≥ 3.14. The `containers/ldsc` submodule is not checked out.
13. **`runs_all.yaml` and any params files**: NOT FOUND, so per-run overrides can only be inferred from folder names and logs.
14. **`results/pseudo_anchor_sets_csd3/`** exists but no script reads it.

### B. Chapter text (`report/ch2.tex`) vs code and outputs

Most quantitative statements reproduce exactly from deg0 outputs. These were checked and **match**: 4,458 / 4,645 / 4,598; 344 anchors / 232 unique; 239–243 / 91–100 / 101–104; out-degree median 3, max 4,206, p99 518 / 818 / 605; in-degree median 8 / 13 / 8, max 251; 3.7 / 5.0 / 4.4 % (max 12.7 %); coverage 0.42 / 0.64 / 0.47, 0.29 / 1.14 / 0.49, 0.05 %; Jaccard 0.37 / 0.37 / 0.28; 97 baselineLD annotations; 47/68 and 1/21; 8 / 8 / 10 and 6 / 8 / 7 of 11; medians 5.4 / 2 / 3.5; τ* q 0.031 and 0.044; 27 nominal; all permutation p-values, 15/20, median p 0.18, q 0.0498; recovery 53 / 43 / 2.3 / 7 %; Jaccard 0.12–0.17 / 0.06–0.14 / 0.27–0.40 → 0.05–0.11; set size 3.4–4.6 → 0.6–0.7 %; τ* 0.21 → 0.15 / 0.08 / 0.02; 26 → 18 / 1 / 0; 11/12; 0.2 → 0.15 and 0.14; "every IMD" lower with the single hub annotation; 50 random repeats; 200 permutations; k = 20; 4 control traits with regulator fits.

Differences and imprecisions:

| # | Text (quote, line) | Code / output value | Source |
|---|---|---|---|
| 1 | "single-cell eQTLs from **12** primary CD4\textsuperscript{+} T cell eQTL studies" (`:57`) | Table 2.1 code counts **7** eQTL resources (suffix of `blood_cell`; per-trait 2–7), across 28 CD4 datasets. Both **sorted-cell (bulk)** and single-cell eQTLs are included | `vis/01_coloc_summary_table.py:12-15,32-40`; `data/coloc_dat.tsv` `exp_type` |
| 2 | "(**12,779** perturbed genes)" (`:31`, `:69`) vs "targeting **12,799** genes" (`:48`) | The two figures in the text disagree with each other. Not verifiable locally: h5ad not available; the suppl table has 11,526 targets with DE contrasts | `data/DE_stats.suppl_table.csv` |
| 3 | "effective knockdowns -- on-target knockdown in at least 50 cells" (`:69`) | The filter also requires `ontarget_significant` (and category "on-target KD"). The 4,458… counts additionally need ≥ 1 edge passing padj < 0.05, \|z\| ≥ 2, \|logFC\| ≥ 0.5 | `extract_de_results.py:77-83` |
| 4 | "we removed the top 1\%, 5\%, and 10\% of knockdowns by number of differentially expressed genes in each condition" (`:125`); Discussion "Removing the top 10\% of knockdowns ranked by their **out-degree**" (`:160`) | Quantiles are taken over all on-target perturbations with ≥ 50 cells (~6,840–7,160 per condition, including zero-DEG ones), ranked by `n_total_de_genes` (not graph out-degree). As a share of the 4,458–4,645 knockdowns in the graph, the removals are **1.5–1.6 %, 7.7–7.8 %, 15.3–15.5 %** | `hubs.py:7-15`; `figures/hub_exclusion/numbers_for_text.md` hub table |
| 5 | Supp. caption: "nested annotations for the top 5, 2.5 and 1\% of **regulators by out-degree**" (`:244`) | Hub annotations are the top perturbations by `n_total_de_genes` among all on-target perturbations, not regulators; same set for every trait | `make_gene_sets_coloc.py:159-163` |
| 6 | "With all knockdowns, pseudo-anchor expansions recovered a median of **39-46\%** of IMD regulator sets" (`:127`) | IMD group medians: Rest **38.5 %**, Stim8hr 46.1 %, Stim48hr 42.4 % → 38–46 % | `figures/hub_exclusion/data/ov_2_group.csv` |
| 7 | "Regulator sets shrank from 3.4-4.6\% to 0.6-0.7\% of the knockdowns with an effect" (`:125`) vs "the median regulator set contained 3.7 / 5.0 / 4.4\% of all effective knockdowns" (`:73`) | Both are correct but use different denominators (4,783… vs 4,458…; Mismatch A6). Read together they look inconsistent | `ov_1c_summary.csv`; `overview_numbers.csv` |
| 8 | Abstract: "A degree-preserving null **fully reproduced** the overlap between diseases' regulator sets" (`:35`) | The degree-aware null does **not** fully reproduce IMD–IMD overlap: median excess 0.066 / 0.097 / 0.106 at 0 %, p = 0.001 (FDR < 0.05), and still 0.032–0.085 (p = 0.001) at 10 % removal. The null is also bin-matched resampling (20 log-degree bins), not strictly degree-preserving | `figures/hub_exclusion/numbers_for_text.md` (degree-aware table); `01b_degree_null.py:1-22` |
| 9 | "anchors were matched to one of the 20 knockdowns closest in out-degree" (`:114`) | k-NN keeps ties at the 20th distance (can be > 20 candidates) and searches within the anchor's (in-degree bin, expression bin) cell, widening if needed. Other anchors are matched by exact (out, in, expression) stratum | `matching.py:177-195,218-238` |
| 10 | "All colocalised genes, **for any trait**, were excluded from the pool" (`:114`) | Correct, and broader than the 18 traits: all 25 GWAS in `coloc_dat.tsv` (277 CD4 H4 > 0.8 genes) | `make_permutation_gene_sets.py:98` |
| 11 | "Median SE($\tau^*$) increased by **about 10\%** with the hub annotations" (`:244`) | Median per-cell ratio of regulator SE(τ*): **1.07** (single hub) and **1.13** (nested) | computed from `build/deg0_…{,_hubannot0.95,_hubannot0.95-0.975-0.99}/heritability/heritability_long.csv` |
| 12 | "pseudo-anchor ... matched gene by gene on baseline expression, in-degree, and out-degree" (`:114`) | Expression is the median DESeq2 baseMean over all contrasts in the condition (5 quantile bins); degrees use the design's filtered edges | `build_screen_expression.py:64`; `matching.py:50-66,113-131` |
| 13 | "Several GWAS were multi-ancestry and were analysed with a European LD reference" (`:186`) | Correct (IS, MI, OA, T1D, T2D → EUR). Not mentioned: T1D has only 65,762 regression SNPs | deg0 logs |
| 14 | Fig. 4 caption: "FDR < 0.05 (Benjamini-Hochberg correction -- for the expanded sets (excluding the anchors set))" (`:105`) | Correct for regulators/targets. Anchors are BH-corrected in a separate family (45 tests); significance also requires Prop._h2 ≥ 0 | `01_collect_results.py:171-185` |
| 15 | Methods section (`:54`) | Empty; nothing to compare | — |

Not checked: the drug-target enrichment statements in the abstract (`:33`, IL-5 / PDE / ALOX5), the target-set Jaccard medians and the 67–88 % figure (`:76`), and the Discussion's toy calculation (`:164-170`).
