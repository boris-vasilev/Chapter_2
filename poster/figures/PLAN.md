# Poster figures — Step 1 plan (inventory only; nothing plotted yet)

Poster: A0 portrait, 3 columns × 265 mm; every figure 255 mm wide.
Design: **deg0** = `deg0_cells50_ot1_p0.05_z2.0_lfc0.5_h40.8_k1-1_w10000_snp1000`
(no ≥75-DEG filter; edges padj < 0.05, |z| ≥ 2, |logFC| ≥ 0.5, no self-edges; ±10 kb windows;
anchors = CD4 coloc H4 > 0.8). No `deg75*` directory, Zhu programme or L2G file is read anywhere below.

---

## 0. Decisions I need from you before Step 2

| # | Decision | My recommendation |
|---|---|---|
| D1 | **The "~69%" figure (panel D) is not in any deg0 output.** See §3. Which number should D show? | Plot the measured recovery (median 38–46% for IMDs; 53% AITD, 43% COA at rest) and drop "69%" from all text |
| D2 | **Seven panels, six two-per-column slots** (§2). Which panel gets dropped or moved? | Keep G (it tests the title's convergence claim directly); move F to a handout or QR-linked supplement. Alternative: keep F and drop G |
| D3 | "Control disease" (A, E): the chapter has **six non-IMD control traits**, not one. Show all six, or name one? | All six as a class ("non-IMD control traits") |
| D4 | Meaning of "control-disease signal at the anchor level" (E). See §1-E | E-left = anchor vs regulator enrichment for IMDs and controls |
| D5 | Panel B: what makes a point "filled"? The two rules disagree a lot for τ* (§1-B) | Fill = BH FDR < 0.05, matching the chapter; CIs drawn unadjusted. Say both in the caption |
| D6 | Colour mapping: 18 traits cannot get CVD-safe individual colours (§2). Colour by **trait class** instead? | Yes: IMD = blue, control = orange, null = grey |
| D7 | Hub definition (G): outputs rank knockdowns by **total DEGs** (`n_total_de_genes`, before the \|logFC\| filter), not graph out-degree | Label "top 1/5/10% of knockdowns by number of genes changed" |
| D8 | Panel C statistic: enrichment (per-permutation values exist) or τ* (not stored per permutation) | Enrichment; coefficient z as a second strip if wanted |
| D9 | `poster/template.potx` **is not in the repo**. Copy it in, or confirm the style spec in your brief is complete | — |

---

## 1. Panel → inputs

Path abbreviations:

- `LDSC` = `results/ldsc/deg0…/`
- `PERM` = `results/ldsc_permutation/deg0…_bins4-5_knn20_seed42/`
- `HL` = `figures/deg0/data/heritability/heritability_long.csv`
- `HX` = `figures/hub_exclusion/data/`
- `PSEUDO` = `results/pseudo_anchor_sets/deg0…/`
- `DIS` = `vis/diseases.csv` (names, `abbrev`, `group`)

**Provenance note.** `HL` and everything in `HX` are produced by your `vis/` collectors from pipeline outputs. They are not raw pipeline files. τ* in particular exists only there (§1-B). I propose to read these tables rather than re-derive them. Each script will assert a spot-check against the raw `.results` / `summary_all.csv`. `vis/hub_exclusion/ov_*.py` and `figures/hub_exclusion/` are **untracked in git**, so the D and G inputs come from uncommitted code. Consider committing it before the poster freezes.

### A. Design schematic (draft, editable SVG)
- **Inputs:** none for the shapes. Counts, if shown, come from files: n traits from `DIS` → `group` (12 IMD / 6 control); n anchors from `figures/deg0/main/table_2_1_traits.csv`; 200 draws from `PERM/summary_all.csv` → `n_perm_completed`.
- **Content:** colocalised anchors → Perturb-seq expansion (upstream regulators / downstream targets) → ±10 kb SNP annotations → S-LDSC (joint fit with baseline-LD v2.2). Side box 1: property-matched pseudo-anchors, matched gene by gene on expression, in-degree and out-degree, expanded with the same rules, 200 draws. Side box 2: six non-IMD control traits (pending D3).
- **Build:** hand-written SVG with `<text>` elements (no matplotlib path conversion), Arial, plus a PDF export.
- **Missing:** nothing.

### B. Enrichment vs τ*, per trait × expansion set, 95% CIs
- **Input:** `HL`, rows `status == "fitted"`, `annot ∈ {regulators_H4, targets_H4}` (89 sets: 68 IMD, 21 control).
- **Columns:** `disease`, `group`, `condition`, `annot`, `n_genes`, `enrichment`, `enrichment_se`, `tau_star`, `tau_star_se`, `enrichment_fdr`/`_sig`, `tau_star_fdr`/`_sig`.
- **Computation:** 95% CI = estimate ± 1.96 × SE (block-jackknife SE from ldsc). τ* = τ · sd(a) · M/h²g, computed by `vis/heritability/01_collect_results.py:142-156` from the `.results` file. I add nothing to it.
- **Layout:** rows = trait (abbrev), left facet = enrichment, right facet = τ*, separately for regulators and targets. Conditions as three dodged markers (shape, not colour). Reference lines in navy at enrichment = 1 and τ* = 0.
- **The two fill rules disagree (D5).** IMD expanded sets:

  | Rule | Enrichment | τ* |
  |---|---|---|
  | 95% CI excludes the null (two-sided, unadjusted) | 49 / 68 | **17 / 68** |
  | BH FDR < 0.05 (chapter rule; τ* one-sided) | 47 / 68 | **2 / 68** |

  The "enrichment yes, τ* no" message holds under both rules, but much more strongly under FDR.
- **Enrichment axis:** 24 of the 89 lower CI bounds are ≤ 0, so a log axis can't show them. Options: a linear axis, or log2 with clipped arrows (the chapter clamps at "≤ 0.1").
- **Caption must say:** τ* is conditional on the baseline-LD v2.2 model **and on the other two gene sets in the same joint fit** (anchors + the other expansion). Your brief mentions only baseline-LD; the chapter text states both.
- **Missing estimates:** schizophrenia has no S-LDSC results (run failed). Osteoarthritis and Alzheimer's (proxy) are partly dropped (< 1,000 SNPs). Asthma (EAS) targets are empty at Rest and 8 h. Shown as "no estimate", with counts from `HL` → `status`.

### C. Observed vs property-matched null (headline)
- **Inputs:**
  - `PERM/<study>_<cond>/permutation_ldsc_perperm.csv`: `perm`, `is_real`, `set`, `enrichment`, `enrichment_se`, `coefficient_z`, `empty`, `dropped`
  - `PERM/summary_all.csv` for the cross-check: `real_enrichment`, `null_enrichment_*`, `empirical_p_enrichment`, `n_perm_completed`
- **Coverage:** only **2 traits, 5 runs**: AITD (Rest, 8 h, 48 h) and childhood-onset asthma (Rest, 48 h; there is no 8 h run). 200 draws each, none dropped or empty. "Per disease" can therefore only mean these two traits. No control trait has a null.
- **Layout:** rows = run, columns = anchors / regulators / targets. Grey = 200 null draws (strip plus 2.5–97.5% band). Observed = point with its S-LDSC 95% CI. Log x-axis; null enrichments ≤ 0.1 clamped at 0.1, as in the chapter's Fig. 5 (I'll count how many).
- **p-values (flag):** the empirical p is (1 + #null ≥ obs)/201. The floor is 0.005, which all anchor runs reach. I would **not** print p on the panel. The figure shows the observed value against the null band; the caption gives the empirical p for anchors. This is the one panel where a p-value arguably helps; your call.
- **τ\* is not available per permutation** (D8). The per-perm CSV has `coefficient`/`coefficient_z`, but not M/h²g. Getting τ* would mean running the collector over 1,005 permutation `.results` files, which I would not do without your go-ahead.

### D. Upstream-regulator overlap: real vs pseudo-anchor expansions
- **Definition used in the outputs** (`vis/permutation/pcommon.py:135-155`): recovery = |pseudo regulators ∩ real regulators| / |real regulators|, one value per draw.
- **Option 1 (no recomputation, recommended):** `HX/ov_2_trait.csv`, rows `pct_removed == 0`. Columns `study`, `condition`, `group`, `n_real`, `hub_median`, `hub_q025`, `hub_q975` give the median and 2.5–97.5% range over 200 draws for all **18 traits × 3 conditions**. The group medians are in `HX/ov_2_group.csv`.
- **Option 2 (full per-draw distribution):** set intersections over `PSEUDO/<study>/perm{1..200}/gene_sets/*_regulators_H4.txt` against the real sets in `LDSC/gene_sets/`. That is 10,800 files, a simple computation but not stored anywhere. `HX/ov_2_checks.csv` confirms that 0% recovery equals the chapter's Fig. 5C for AITD and COA (max |diff| = 0).
- **Which pseudo-set directory?** `PSEUDO` was regenerated locally by `vis/hub_exclusion/ov_02_pseudo_sets.py`, which calls the pipeline's `make_permutation_gene_sets.py`. `results/pseudo_anchor_sets_csd3/…` is the cluster copy (same 18 × 3 × 200 draws, plus `permreal`). `ov_pseudo_reference_check.csv` shows a sample of 25 sets is identical.
- **Layout:** rows = trait, three condition columns, median dot with 95%-of-draws bar, colour by class, n_real per trait printed at the right.
- **Missing:** the "~69%" (see §3).

### E. Leakage / convergence
- **E-left (anchor-level signal, pending D4):** `HL`, `annot ∈ {H4_genes, regulators_H4}`, columns `enrichment`, `enrichment_se`, `enrichment_fdr`, `group`. Anchor estimates are effectively condition-invariant (identical annotation; e.g. MI 68.1 / 67.9 / 67.9), so one condition is enough (Rest, with the invariance stated). Control anchors are fitted for only **3 of 6** controls: MI (20 genes, FDR 0.020), T2D (21, FDR 0.007) and IS (3 genes, CI spans roughly −470 to 815). OA and Alzheimer's (proxy) anchors were dropped; schizophrenia's run failed.
  - Reading: control traits' own anchors carry their heritability, while their expanded sets do not (1 of 21 control expanded sets has FDR < 0.05: IS 8 h regulators).
  - **Not available:** any cross-trait test (IMD expanded sets scored against control GWAS). Every S-LDSC run uses a trait's own sets only.
- **E-right (cross-IMD regulator sharing):** `HX/jaccard_degree_null_pairs.csv`, `variant == "deg0"`, `pct_excluded == 0`. Columns `condition`, `pair_class`, `observed`, `expected_degree`, `excess_degree`. The summaries are in `HX/h1e_degree_null_summary.csv` (`median_excess_degree`, `q25`, `q75`, `null_median_q95`, `fdr`, `n_pairs`).
- **Choice: dot/strip plot by pair class, not an 18 × 18 heatmap.** At 24 pt, even the abbreviated labels leave each heatmap cell about 10 mm, and colour differences between Jaccard 0.27 and 0.40 are hard to read from 2 m. A strip of observed Jaccard per pair (x = IMD–IMD / IMD–control / control–control, one column per condition), with the degree-aware expectation for the same pairs in grey, puts the comparison on a position axis. That is easier to read at a distance and shows the key fact: shared regulators are high everywhere, and IMD–IMD pairs sit above the degree-aware expectation. Related-GWAS pairs (4, same study) are excluded, as in the outputs.
- **CI caveat:** pairs are not independent (each trait is in 17 pairs), so a naive 95% CI on the median is wrong. I propose to show the IQR (descriptive) and the degree-null 95th percentile line, both from the file, and say so in the caption.

### F. In-degree vs baseline expression (power confounding)
- **Inputs:**
  - `LDSC/DE_results.csv` (deg0 edge table, 1.16 M rows): `culture_condition`, `cis_ensg`, `trans_ensg`, `logFC`
  - `data/screen_expression.tsv`: `gene` (Ensembl), `condition`, `base_mean` (the median DESeq2 baseMean across 11,287 contrasts per gene; output of the permutation pipeline's BUILD_EXPRESSION and the quantity the null matching uses)
- **Computation needed (not stored with Ensembl IDs):** in-degree = number of knockdowns with an edge into the gene, after |logFC| ≥ 0.5 and self-edge removal. Genes measured but never hit get in-degree 0 (563 / 411 / 488 genes at Rest / 8 h / 48 h). Verified: this gives exactly the in-degree distribution in `figures/deg0/data/degrees.csv` (median 8 / 13 / 8, max 251 / 189 / 194). That file is keyed by gene symbol, hence the recount on Ensembl IDs.
- **Plot:** binned means. 20 equal-count bins of log10 `base_mean` per condition (≈ 514 genes per bin), mean in-degree with a t-based 95% CI. Conditions as line style plus marker in navy/grey. Disease colours aren't used, since this panel has no diseases. Report Spearman ρ and n per condition (n = 10,282 measured genes).
- **Caption:** "consistent with detection power". Expression and in-degree could also be linked biologically.
- **Also note:** `DE_results.csv` → `base_DESeq2` varies by contrast for the same target (84% of targets), so I use `screen_expression.tsv` rather than per-edge baseMean.

### G. Hub exclusion: top 1 / 5 / 10% per condition
Outputs exist for all three thresholds (`results/ldsc/hub0.99|0.95|0.90_deg0…`, collected in `HX`).
- **G-left (cross-trait regulator overlap):** `HX/ov_1b_summary.csv`. Columns `pct_removed`, `condition`, `pair_class`, `hub` (median Jaccard after hub removal), `random_median`, `random_q025`, `random_q975` (50 random removals of the same number of knockdowns), `n_pairs`.
- **G-right (heritability):** `HX/h2b_summary.csv`, `set_type == "Regulators"`, per `condition`. Columns `median_tau_star`, `median_log2_enrichment`, `n_sig_enrichment`, `n_sig_tau_star`, `n_sets`, `n_fitted`. Per-set estimates with SE are in `HX/h2a_estimates.csv` (`tau_star`, `tau_star_se`, `pct_excluded`, `group`).
- **CI caveat:** the hub-removal medians are deterministic. The random-removal band is a 2.5–97.5% range over 50 repeats, not a CI. Medians of τ* across traits have no CI in the outputs. Options: show per-set τ* ± 95% CI as faint points behind the median, or state the omission. A Δτ* test exists (`HX/h2c_delta.csv`) but is flagged as conservative (it ignores covariance between nested annotations).
- **Hub counts per threshold** (`HX/hub_regulators.csv`): 69–72 / 342–358 / 685–715 knockdowns. The minimum total DEGs to count as a hub is 1,363–1,997 / 377–482 / 131–153.
- **Hub ranking metric (D7):** `n_degs` = `n_total_de_genes`. For example TADA2B has 4,681 DEGs at Rest, while the largest out-degree in the Rest edge graph is 1,728.
- **Pair-count mismatch:** IMD–IMD pairs are n = 61 in `ov_1b_summary.csv` but n = 62 in `h1e_degree_null_summary.csv` (12 IMDs → 66 pairs, minus 4 related = 62). I'll report whichever file a panel reads and flag this for you.

---

## 2. Style decisions

**Fonts.** Arial is installed (`/System/Library/Fonts/Supplemental/Arial*.ttf`). All text will be ≥ 24 pt at 255 mm width. `svg.fonttype = "none"` and `pdf.fonttype = 42` keep text editable. Text #676767; navy #2E2D62 for reference lines.

**CVD check (colorspacious, CAM02-UCS ΔE, 100% severity).** Run in a throwaway env with `uv run --no-project --with colorspacious`. The project is not modified yet; Step 2 will `uv add colorspacious`.

| Candidate set | normal | deuteranopia | protanopia |
|---|---|---|---|
| blue #1E5DF8 + orange #FF9D1B | 75.5 | 73.8 | 67.6 |
| + grey null #9B9B9B | 35.0 | 33.7 | 31.3 |
| + navy reference | 29.0 | 28.5 | 31.3 |
| blue + orange + teal #00A788 | 44.9 | 33.9 | 23.9 |
| blue + orange + magenta #BE2BBB | 42.9 | **13.5** | **10.7** (magenta ≈ blue) |
| all 7 highlights | 10.5 | **5.3** (orange ≈ yellow) | **6.0** (orange ≈ green) |

**Proposal (D6).** Two data colours: **IMD = blue, non-IMD control = orange**; grey for null distributions, navy for reference lines. Teal is the reserve third colour (worst case ΔE 24). Magenta, yellow, green and red are not used. Within a class, traits are told apart by row labels, conditions by marker shape and line style.

**Heights.** Assumes about 35 mm per two-sentence 24 pt caption plus 10 mm gaps in the ~415 mm column body.

| Column | Top | Bottom | Figures + captions |
|---|---|---|---|
| 1 | A 140 mm | B 190 mm | 330 + 70 + 10 = 410 |
| 2 | C 190 mm | D 140 mm | 410 |
| 3 | E 180 mm | G 150 mm (or F 140) | 410 / 400 |

All of A–G (7 panels) doesn't fit two per column. A third panel in column 3 would force E, F and G below about 110 mm, under your minimums (D2).

**Abbreviations on axes** come from `DIS` → `abbrev` (AITD, AOA, COA, ASTH-EAS, AD = atopic dermatitis, CD, IBD, UC, RA-EAS, RA-EUR, SLE, T1D; ALZ, IS, MI, OA, SCZ, T2D) and are defined in each caption. The chapter's Figs 6–7 use the same codes.

---

## 3. Where the chapter text and the outputs disagree (not resolved; listed for you)

Line references are to the PDF text (`poster/context/ch2.pdf`, page shown).

1. **"~69%" (your brief, panel D).** Not reproduced by any deg0 output. Rest recovery is 53.4% (AITD) and 43.2% (COA). Across conditions the AITD medians run 52–58%. IMD group medians are 38.5 / 46.1 / 42.4% (Rest / 8 h / 48 h; `HX/ov_2_group.csv`), and no trait's median exceeds 58%. I also checked the reverse direction (share of pseudo regulators in the real set: 38–59%) and Jaccard (26–41%). Neither gives 69%. The deg75 AITD Rest value was 65.8% (`notes/ch2_update_guide.md` §4.9), but deg75 is out of scope.
2. **Abstract (p1): "A degree-preserving null fully reproduced the overlap between diseases' regulator sets".** In `HX/h1e_degree_null_summary.csv`, IMD–IMD median excess over the degree-aware expectation is 0.066 / 0.097 / 0.106 at 0% (FDR 0.001) and stays FDR < 0.05 at every hub threshold. The null reproduces IMD–control and control–control overlap only after hub removal (≥ 5%). As stated, the claim is contradicted.
3. **Hub ranking.** Your brief says top "out-degree regulators". Chapter Fig. 6 says "by number of differentially expressed genes", and Fig. S4 says "by out-degree". The outputs rank by `n_total_de_genes` (D7).
4. **τ\* conditioning.** Your brief: "conditional on the baseline-LD model". Chapter p8–9 and the outputs: conditional on baseline-LD v2.2 **and** the other two gene sets in a joint fit (`.log` → `--ref-ld-chr baselineLD.,<custom>`; 3 custom categories per `.results`).
5. **Matching criteria.** Abstract: "matched on size, expression and degree". Results p9: "baseline expression, in-degree, and out-degree". Code, per the update guide §2: a zero bin plus 4 quantile bins for each degree, 5 expression bins, and k-NN (k = 20) on out-degree for knocked-down anchors **within the same in-degree × expression cell**. The cell restriction isn't stated in the text. Size is matched only implicitly (gene by gene).
6. **Pseudo-anchor recovery, p12:** "39–46% of IMD regulator sets". Outputs give 38.5–46.1%. The Discussion's "on average 40%" and "dropped to 5% on average" are medians, not means.
7. **Number of genes screened:** 12,779 (abstract, p6) vs 12,799 (p2). Neither is in the outputs. The local DE table has 11,526 distinct contrasts.
8. **Drug-target enrichment** (abstract, p1: "IL-5, PDE and ALOX5 inhibitors"): no deg0 drug-target outputs exist. Not used on the poster.
9. **Fig. S5** (in-degree vs expression bias) is an empty placeholder in the chapter, so panel F has no chapter counterpart to check against.
10. **Matches I checked** (no action needed): τ* FDR 0.031 / 0.044 (AITD 48 h, RA-EAS 8 h regulators); 47/68 IMD vs 1/21 control expanded sets enriched; 27/68 nominal τ* p < 0.05 (the text calls these "combinations"; they are sets); median τ* 0.21 → 0.15 / 0.08 / 0.02 and significant sets 26 → 18 / 1 / 0 under hub removal; IMD–IMD Jaccard 0.27–0.40 → 0.05–0.11 at 10%; empty target sets (AST-EAS Rest and 8 h, ALZ 8 h).

`notes/ch2_update_guide.md` already lists many more deg75 → deg0 text changes. I've repeated only those that touch poster panels.

---

## Step 2: decisions as applied

D1–D3 and D5–D9 as you specified. **D4 was left as a template placeholder.** I applied the option your
note spelled out: E-left dropped; panel E = cross-trait regulator sharing only, at full height (180 mm).
Final heights: A 140, B 190 | C 190, D 140 | E 180, G 150 mm. F is built at 255 × 140 mm for the chapter.

## Revision 1 (applied)

- Poster build = A, B, C, D, G. E deleted; F is chapter-only (`uv run python panel_F.py` → `out/chapter/`).
  No excess-Jaccard / degree-aware-null content on poster panels or captions.
- G top row: observed median Jaccard by pair class vs % hubs removed, with random removal (grey) from
  `ov_1b_summary.csv` (61 IMD–IMD pairs).
- A: toy network + A2 (share of knockdowns changing ≥ k genes, with top 10/5/1% lines). A2 plots the hub
  ranking metric (`n_total_de_genes`), not graph out-degree, so the lines mark exactly the hubs removed.
- B: regulators only.
- Checks (not panels): `checks/pseudo_jaccard.py` → `out/checks/pseudo_jaccard_summary.csv`.

## 4. Step 2 deliverables (after your confirmation)

`poster/figures/`:
- `poster_style.py`: fonts, colours, sizes, save helper → `out/*.pdf` + `out/*.svg`
- `panel_A.py` … `panel_G.py`: each prints the numbers it plots
- `make_all.py`
- `NUMBERS.md`, `CAPTIONS.md`

Dependencies via `uv add colorspacious` (everything else is already in `pyproject.toml`). No pipeline file is written to; all outputs go under `poster/figures/out/`.
