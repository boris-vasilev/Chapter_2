# Anchor overlap with regulator and target sets (deg0 main design)

Design `deg0_cells50_ot1_p0.05_z2.0_lfc0.5_h40.8_k1-1_w10000_snp1000`. Script: `analyses/anchor_overlap/anchor_overlap.py`, run from the repo root. It only reads inputs; no existing file was changed.

Each statement is labelled **[computed]** (read directly from the outputs in this folder) or **[interpretation]**.

## Files

| File | Contents |
|---|---|
| `anchor_overlap.csv` | One row per trait × condition × set (18 traits × 3 conditions × {regulators, targets} = 108 rows): gene-level overlap (step 1), bp share `s_bp_share` (step 2), and the additive approximation (step 3) for fitted sets |
| `bp_proxy_check.csv` | bp proxy vs LDSC `prop_snps` for the 89 fitted sets |
| `anchor_overlap_matched_null.csv` | Step 5: real vs 200 pseudo-anchor sets, AITD (3 conditions) and childhood-onset asthma (COA; Rest, Stim48hr) |

## Methods

- **SNP counts: bp proxy used, not annotation files.** [computed] There are no `.annot.gz` files under `results/ldsc/deg0_…/` and no 1000G `.bim` files under `~/PhD`. So `s` is the bp of (set windows ∩ anchor windows) divided by the bp of the set windows. Windows are the gene body ± 10 kb, merged per chromosome on chr 1–22 (as in `make_annot.py --windowsize 10000`). Coordinates come from `gene_coord.txt` (GRCh37), or `gene_coord_hg38.txt` (GRCh38) for AITD and T1D.
- **The proxy matches LDSC's SNP counts closely.** [computed] Across the 89 fitted sets, bp in set windows against LDSC `prop_snps` gives Pearson r = 0.998 (GRCh37, n = 77) and 0.999 (GRCh38, n = 12). SNP density varies about two-fold between sets (prop_snps per Mb 1.9–3.7 × 10⁻⁴). For the small intersections that make up `s`, a bp share can therefore be off by up to about that factor.
- **Step 3 is a crude additive approximation.** It uses contribution ≈ s·E_anchor + (1 − s)·1 and E_non-anchor ≈ (E_set − s·E_anchor)/(1 − s). E_anchor and E_set are the marginal enrichments from the same joint fit (`heritability_long.csv`). The approximation ignores LD between windows: SNPs just outside anchor windows that tag anchor signal are counted as non-anchor. It also treats the anchor windows inside the set as enriched at the anchor set's average level.
- **Derived column.** `frac_excess_from_anchor` = s·(E_anchor − 1)/(E_set − 1) is the share of the set's excess enrichment attributed to anchor windows. It is only defined when E_set > 1, and it is unstable when E_set is close to 1.
- **"Significance-relevant level".** [computed] Among the 89 expanded sets, (E − 1)/SE runs from 2.05 for the weakest set significant at FDR < 0.05 to 2.13 for the strongest non-significant set. (LDSC's `enrichment_z` correlates with (E − 1)/SE at r = 0.995.) I report how many implied non-anchor enrichments fall below 1, below 1.96 and below 2.05 in (E_non-anchor − 1)/SE_set units. This uses the set's own SE and is a descriptive marker, not a re-test.

## Step 1: gene-level overlap

[computed] Each cell is the median [min–max] over trait × conditions with a non-empty set.

| | IMD regulators (n = 36) | IMD targets (n = 34) | Control regulators (n = 18) | Control targets (n = 17) |
|---|---|---|---|---|
| Anchors | 23.5 [7–63] | 24 [7–63] | 11 [3–21] | 17 [3–21] |
| Set size | 248.5 [27–589] | 251.5 [1–2131] | 98 [2–180] | 38 [1–158] |
| Anchors in set | 1 [0–5] | 1 [0–19] | 0 [0–2] | 0 [0–2] |
| Fraction of set genes that are anchors | 0.43 % [0–3.7 %] | 0.43 % [0–2.0 %] | 0 [0–2.2 %] | 0 [0–5.3 %] |
| Fraction of anchors in set | 4.6 % [0–29 %] | 6.7 % [0–44 %] | 0 [0–12 %] | 0 [0–12 %] |
| Set genes whose window overlaps an anchor window | 2 [0–11] | 2.5 [0–39] | 1 [0–6] | 0 [0–4] |
| …as a fraction of the set | 0.67 % [0–7.4 %] | 0.81 % [0–3.6 %] | 1.3 % [0–5.9 %] | 0 [0–7.9 %] |

- [computed] The largest gene-level overlaps are:
  - AITD Stim8hr targets: 19 of 2,125 genes are anchors; 39 have a window overlapping an anchor window.
  - COA Stim8hr targets: 12 of 2,131.
  - AITD Rest and Stim8hr regulators: 11 genes each with window overlap (2 and 3 of them anchors).
- [computed] In most sets, the count of genes whose window overlaps an anchor window is about 1–2× the count of anchor genes. Neighbouring genes add a few genes per set at most.

## Step 2: SNP-level (bp) share inside anchor windows

[computed] `s_bp_share`, median [min–max]:

| | IMD regulators | IMD targets | Control regulators | Control targets |
|---|---|---|---|---|
| All non-empty sets | 0.51 % [0–3.5 %] (n = 36) | 0.39 % [0–2.6 %] (n = 34) | 0.39 % [0–2.6 %] (n = 18) | 0 [0–5.6 %] (n = 17) |
| Fitted sets only | 0.51 % [0–3.5 %] (n = 36) | 0.43 % [0–2.6 %] (n = 32) | 0.39 % [0–1.6 %] (n = 12) | 0.36 % [0–0.81 %] (n = 9) |

[computed] The trait × condition × sets with the largest `s`:

| Set | s | Note |
|---|---|---|
| SCZ Rest targets | 5.6 % | not fitted (SCZ run failed) |
| SLE Rest regulators | 3.5 % | 27 genes |
| SCZ Stim8hr targets | 3.0 % | not fitted |
| AITD Rest targets | 2.6 % | |
| SCZ Rest regulators | 2.6 % | not fitted |
| SCZ Stim48hr regulators | 2.4 % | not fitted |
| SLE Stim48hr regulators | 2.4 % | |
| Adult-onset asthma (AOA) Stim48hr targets | 2.4 % | |
| SCZ Stim8hr regulators | 1.9 % | not fitted |
| AITD Stim48hr targets | 1.8 % | |

## Step 3: approximate anchor contribution to set enrichment

[computed] For the 84 fitted sets where the trait × condition anchor set was also fitted, median [min–max]. Not computed for 5 control sets: ALZ targets ×2 and OA regulators ×3, whose anchor annotation was dropped (< 1,000 SNPs).

| | IMD regulators (n = 36) | IMD targets (n = 32) | Control regulators (n = 9) | Control targets (n = 7) |
|---|---|---|---|---|
| E_anchor | 77.5 [22.2–264.9] | 75.7 [22.2–264.9] | 67.9 [29.6–174.0] | 67.9 [29.6–173.4] |
| E_set (observed) | 5.37 [2.11–14.12] | 3.53 [1.80–12.69] | 2.48 [0.25–14.63] | 2.28 [0.85–3.78] |
| Anchor-only prediction s·E_anchor + (1 − s) | 1.29 [1.00–10.12] | 1.25 [1.00–3.39] | 1.36 [1.04–3.74] | 1.14 [1.00–1.54] |
| Implied E_non-anchor | 4.71 [1.54–9.29] | 2.86 [1.43–12.69] | 2.10 [0.19–12.07] | 2.14 [0.30–3.78] |
| Share of excess enrichment from anchor windows | 7.7 % [0–77 %] | 11.6 % [0–85 %] | 19 % [11–190 %]* (n = 6) | 16 % [0–71 %] (n = 6) |

\* The 190 % is MI Stim8hr regulators, where E_set = 1.19, so the ratio is unstable.

- [computed] Pooled over all 84 sets: median s = 0.50 %, median share of excess from anchors = 10.7 % (75th percentile 24 %, 90th percentile 40 %).
- [computed] Sets where anchor windows account for the most of the excess: AOA Stim48hr targets (85 %; E_set 3.81 → E_non-anchor 1.43), SLE Rest regulators (77 %), T2D Rest targets (72 %, E_set 1.27), RA-EAS Rest regulators (52 %), SLE Stim8hr and Stim48hr regulators (50 %, 48 %).

### Step 4: implied non-anchor enrichment against the significance-relevant level

[computed] All 48 sets significant for enrichment at FDR < 0.05 (47 IMD, 1 control) have a fitted anchor estimate.

- **Implied E_non-anchor ≤ 1:** 5 of 84 fitted sets, none of them significant. These are MI Rest targets (0.30), MI Stim8hr regulators (0.83), and T2D regulators in all three conditions (0.66, 0.94, 0.19). Their observed E_set was already 0.25–1.27.
- **(E_non-anchor − 1)/SE_set below 1.96:** 4 of the 48 significant sets.
- **…below 2.05** (the weakest significant set): 6 of the 48 significant sets. They are listed below, with (E_set − 1)/SE_set shown for comparison.

| Set | Anchors in set | s | E_set (± SE) | (E_set − 1)/SE | E_non-anchor | (E_non-anchor − 1)/SE |
|---|---|---|---|---|---|---|
| AOA Stim48hr targets | 6 | 2.4 % | 3.81 ± 0.69 | 4.08 | 1.43 | 0.62 |
| AD Rest regulators | 1 | 0.9 % | 4.05 ± 1.28 | 2.39 | 2.94 | 1.51 |
| IS Stim8hr regulators (control) | 0 | 0.7 % | 7.68 ± 3.26 | 2.05 | 6.53 | 1.70 |
| COA Stim48hr targets | 7 | 1.6 % | 3.85 ± 0.88 | 3.24 | 2.68 | 1.91 |
| AD Stim8hr regulators | 1 | 0.5 % | 3.39 ± 0.89 | 2.69 | 2.79 | 2.01 |
| SLE Rest targets | 1 | 0.1 % | 3.78 ± 1.25 | 2.22 | 3.55 | 2.04 |

- [computed] The other 42 significant sets stay at or above 2.05 on this scale.
- [interpretation] Only AOA Stim48hr targets has an excess that is mostly anchor windows. The other five sit near the threshold to begin with, so a small shift moves them below it.

## Step 5: anchor content in the matched pseudo-anchor null

These use the gene sets the permutation run actually fitted (`results/ldsc_permutation/deg0_…_bins4-5_knn20_seed42/{trait}/perm1…perm200/gene_sets`). `permreal` was excluded: [computed] it is identical to the main-design sets. "Any coloc gene" means the 277 genes with CD4 H4 > 0.8 for any of the 25 traits in `coloc_dat.tsv`; pseudo-anchors themselves are drawn from outside this set. p = (1 + #null ≥ real)/201.

[computed]

| Set | Any-coloc genes: real | Any-coloc genes: null median [2.5–97.5 %] | p | Own-anchor bp share: real | Own-anchor bp share: null median | p | Enrichment p in the matched null (`summary_all.csv`) |
|---|---|---|---|---|---|---|---|
| AITD Rest regulators | 1.44 % | 1.28 % [0.65–2.12] | 0.38 | 1.15 % | 0.34 % | 0.015 | 0.085 |
| AITD Rest targets | 4.12 % | 1.52 % [0–4.63] | 0.075 | 2.64 % | 0.26 % | 0.095 | 0.48 |
| AITD Stim8hr regulators | 2.21 % | 1.89 % [1.29–2.75] | 0.19 | 1.17 % | 0.98 % | 0.16 | 0.43 |
| AITD Stim8hr targets | 3.15 % | 2.89 % [1.73–4.72] | 0.40 | 1.50 % | 1.11 % | 0.21 | 0.21 |
| AITD Stim48hr regulators | 2.25 % | 1.84 % [1.22–2.76] | 0.22 | 1.41 % | 0.65 % | 0.045 | 0.010 |
| AITD Stim48hr targets | 4.13 % | 2.80 % [1.06–5.51] | 0.11 | 1.83 % | 1.15 % | 0.25 | 0.085 |
| COA Rest regulators | 1.20 % | 1.29 % [0.39–2.41] | 0.57 | 0 | 0.71 % | 1.00 | 0.15 |
| COA Rest targets | 2.90 % | 2.85 % [1.46–4.70] | 0.49 | 0.14 % | 0.17 % | 0.52 | 0.45 |
| COA Stim48hr regulators | 3.09 % | 1.77 % [0.91–2.90] | **0.015** | 1.77 % | 0.80 % | **0.020** | **0.005** |
| COA Stim48hr targets | 3.28 % | 2.66 % [0.90–5.15] | 0.28 | 1.60 % | 0.23 % | 0.10 | 0.23 |

- [computed] The real set's any-coloc fraction is above the null median in 9 of 10 runs. It is outside the null 95 % range only for COA Stim48hr regulators.
- [computed] Pseudo-anchor expansions also pick up the trait's real anchors as regulators or targets (null own-anchor bp share 0.2–1.2 %).
- [computed] A crude gap estimate is Δs_own × (E_anchor − 1), using the real-minus-null-median own-anchor bp share. For the two sets that beat the null on enrichment, it gives:
  - AITD Stim48hr regulators: ≈ 0.20 of a real-minus-null-median enrichment gap of 1.26.
  - COA Stim48hr regulators: ≈ 0.72 of a gap of 2.16.
- [interpretation] On these numbers, anchor content explains roughly 15 % (AITD) and 33 % (COA) of how far those sets beat the null. That is not enough to account for either result on its own terms. The estimate is cruder than step 3, because the null fits do not contain the real anchor annotation.

## Interpretation

[interpretation] Anchors make up a small part of the expanded sets: typically about 1 gene and 0.5 % of window bp per set, never more than 3.5 % of a fitted set's bp. But anchor windows are 22–265-fold enriched, so even this small share carries weight. Under the additive approximation it accounts for a median of about 10 % of the regulator and target sets' excess enrichment, and for over half of it in a handful of sets:
- AOA Stim48hr targets;
- SLE regulators, which are not significant;
- RA-EAS Rest regulators.

Removing that share leaves the implied non-anchor enrichment above 1 in every significant set. Only six of the 48 significant sets drop below the weakest-significant level on a descriptive (E − 1)/SE scale. For most of them the reason is that they started near the threshold; only for AOA Stim48hr targets is it a real anchor effect. So the main result (most IMD regulator and target sets are enriched) does not appear to rest on anchor overlap.

The same arithmetic suggests that anchors add materially to the size of a few marginal enrichments, so per-set magnitudes should be read with that in mind. Joint τ*, which conditions on the anchor annotation, is already the cleaner measure. In the matched null, real expansions tend to carry slightly more coloc and own-anchor content than pseudo-anchor expansions. The excess is clear only for COA Stim48hr regulators, which is also the strongest matched-null result, and by the crude estimate anchor content covers about a third of that set's margin over the null.

Two caveats limit all of these numbers: the bp proxy for SNP counts, and the fact that the approximation ignores LD. Recomputing the marginal enrichment of each set with anchor windows removed, using annotation files on CSD3, would settle this directly.
