#!/usr/bin/env python
"""Build every Chapter 2 figure, table, data file and number used in the report.

  cd vis && uv run 00_build_all.py [--schematic PATH|none]

Empties figures/ch2/, then runs the scripts below in order. Each script writes
straight to its final place, named as in the report (Thesis/Chapter_1/
figures/ch2/): figures/ch2/{main,supp}/... for figures and tables,
figures/ch2/data/ for the plotted values, figures/ch2/numbers_for_text.md for
the numbers quoted in ch2.tex. Finally writes figures/ch2/INDEX.md and fails
if any file there is missing from the index, or indexed but missing.

Inputs: results/ldsc/<deg0>, the hub-exclusion and hub-annotation designs,
results/ldsc_permutation/<deg0>_bins4-5_knn20_seed42 and the pseudo-anchor
sets in results/pseudo_anchor_sets/<deg0> (ov_02 builds any that are missing;
complete ones are skipped).
"""

import argparse
import shutil
import subprocess
import sys

from common import HERE, OUT

HX = "hub_exclusion"

# (script, extra args); run from vis/ with `uv run`, in this order.
RUNS = [
    # inputs shared by later steps
    (f"{HX}/00_checks.py", []),          # hub lists + rebuild checks (fails loudly)
    (f"{HX}/01_pseudo_sets.py", []),     # matched pseudo-anchor sets (04_jaccard, 03_recovery)
    ("heritability/01_collect_results.py", []),  # data/heritability_long.csv (05, 02)
    # main chapter
    ("01_coloc_summary_table.py", []),
    ("03_condition_size_change.py", []),
    ("04_jaccard_heatmaps.py", []),
    ("05_perturbation_graph.py", []),
    ("07_fig_2_1.py", []),                  # --schematic appended below
    ("heritability/02_fig_4_heritability.py", []),
    ("heritability/04_fig_s_scatter.py", []),
    ("permutation/fig_5_matched_null.py", []),
    # hub exclusion
    (f"{HX}/02_overlap.py", []),
    (f"{HX}/03_recovery.py", []),
    (f"{HX}/04_collect_heritability.py", []),
    (f"{HX}/fig_overlap.py", []),
    (f"{HX}/fig_heritability.py", []),
    (f"{HX}/fig_hub_annotation.py", []),
    # numbers quoted in the text (reads the data/ files above)
    ("numbers_for_text.py", []),
]

# Every file in figures/ch2/: path -> (script, description).
O, H, P = "hub_exclusion/00_checks.py", "heritability", "05_perturbation_graph.py"
INDEX = {
    "INDEX.md": ("00_build_all.py", "This index."),
    "numbers_for_text.md": ("numbers_for_text.py",
                            "Numbers quoted in ch2.tex, by Results paragraph, with sources."),
    # main
    "main/table_2_1_traits.tex": ("01_coloc_summary_table.py", "Table 2.1: traits."),
    "main/overview.pdf": ("07_fig_2_1.py", "Study design, anchor coverage, anchor overlap."),
    "main/graph_and_sets.pdf": (P, "Graph degrees, SNP coverage, set sizes, largest-anchor share."),
    "main/regulator_overlap.pdf": ("04_jaccard_heatmaps.py",
                                   "Regulator Jaccard per condition + observed vs matched pseudo-anchors."),
    "main/heritability/heritability_dot_plot.pdf": (f"{H}/02_fig_4_heritability.py",
                                                    "S-LDSC enrichment and τ*."),
    "main/permutation/matched_null.pdf": ("permutation/fig_5_matched_null.py",
                                          "Matched pseudo-anchor null and recovery."),
    "main/hub_exclusion/overlap.pdf": (f"{HX}/fig_overlap.py",
                                       "Overlap, set size and recovery after hub removal."),
    "main/hub_exclusion/heritability.pdf": (f"{HX}/fig_heritability.py",
                                            "Regulator τ* after hub removal."),
    # supp
    "supp/set_size_by_condition.pdf": ("03_condition_size_change.py", "Set sizes by condition."),
    "supp/target_overlap.pdf": ("04_jaccard_heatmaps.py", "Target Jaccard per condition."),
    "supp/heritability/enrichment_vs_tau.pdf": (f"{H}/04_fig_s_scatter.py", "Enrichment vs τ*."),
    "supp/hub_exclusion/hub_annotation.pdf": (f"{HX}/fig_hub_annotation.py",
                                              "Regulator τ* with hub annotations in the model."),
    # data
    "data/table_2_1_traits.csv": ("01_coloc_summary_table.py", "Table 2.1 values."),
    "data/set_size_by_condition_tests.csv": ("03_condition_size_change.py",
                                             "Friedman / Wilcoxon tests and fold changes."),
    "data/anchor_coverage.csv": ("07_fig_2_1.py", "Anchor category per trait x condition."),
    "data/jaccard_anchors_observed.csv": ("07_fig_2_1.py", "Anchor-set Jaccard matrix."),
    "data/jaccard_regulators_matched_null.csv": ("04_jaccard_heatmaps.py",
                                                 "Observed vs matched-null median Jaccard."),
    "data/degrees.csv": (P, "Out- and in-degree per gene x condition."),
    "data/set_sizes.csv": (P, "Set size per trait x condition x set."),
    "data/genome_coverage.csv": (P, "% of reference SNPs per set."),
    "data/largest_anchor_share.csv": (P, "Share of each set from its largest anchor."),
    "data/overview_numbers.csv": (P, "Per-condition graph and set-size summaries."),
    "data/heritability_long.csv": (f"{H}/01_collect_results.py",
                                   "S-LDSC per trait x condition x set, with FDR."),
    "data/ldsc_runs.csv": (f"{H}/01_collect_results.py", "S-LDSC run status."),
    # hub exclusion data
    "data/hub_exclusion/ov_checks.csv": (O, "Hub-list and rebuild checks (A-D)."),
    "data/hub_exclusion/ov_hub_lists.csv": (O, "Hub lists per condition x quantile."),
    "data/hub_exclusion/ov_hub_cutoffs.csv": (O, "Implied DEG-count cut-offs."),
    "data/hub_exclusion/ov_hub_crosscheck.csv": (O, "Cross-check against the supplementary table."),
    "data/hub_exclusion/ov_pseudo_generation.csv": (f"{HX}/01_pseudo_sets.py",
                                                    "Pseudo-anchor set generation log."),
    "data/hub_exclusion/ov_pseudo_reference_check.csv": (f"{HX}/01_pseudo_sets.py",
                                                         "Pseudo sets vs the permutation run."),
    "data/hub_exclusion/ov_1a_pairs.csv": (f"{HX}/02_overlap.py", "Pairwise Jaccard per removal."),
    "data/hub_exclusion/ov_1b_by_removal.csv": (f"{HX}/02_overlap.py",
                                                "Median Jaccard per random repeat."),
    "data/hub_exclusion/ov_1b_summary.csv": (f"{HX}/02_overlap.py",
                                             "Median Jaccard by pair class, hub vs random."),
    "data/hub_exclusion/ov_1c_by_removal.csv": (f"{HX}/02_overlap.py",
                                                "Median set size per random repeat."),
    "data/hub_exclusion/ov_1c_summary.csv": (f"{HX}/02_overlap.py",
                                             "Median set size, hub vs random."),
    "data/hub_exclusion/ov_2_trait.csv": (f"{HX}/03_recovery.py", "Pseudo-anchor recovery per trait."),
    "data/hub_exclusion/ov_2_group.csv": (f"{HX}/03_recovery.py", "Recovery median by group."),
    "data/hub_exclusion/ov_2_checks.csv": (f"{HX}/03_recovery.py",
                                           "Recovery checks against the permutation run."),
    "data/hub_exclusion/heritability_long.csv": (f"{HX}/04_collect_heritability.py",
                                                 "S-LDSC for the hub-exclusion designs."),
    "data/hub_exclusion/h2b_summary.csv": (f"{HX}/fig_heritability.py",
                                           "Median τ* and significant counts per removal."),
    "data/hub_exclusion/h2c_paired.csv": (f"{HX}/fig_heritability.py",
                                          "Per-trait mean τ*, all knockdowns vs removed."),
    "data/hub_exclusion/h3a_tau_star_by_model.csv": (f"{HX}/fig_hub_annotation.py",
                                                     "Per-trait mean τ* (and SE) per hub model."),
    "data/hub_exclusion/h3_regulator_status.csv": (f"{HX}/fig_hub_annotation.py",
                                                   "Fit status per trait x condition x model."),
}
for _s in ("regulators", "targets"):
    for _c in ("Rest", "Stim8hr", "Stim48hr"):
        INDEX[f"data/jaccard_{_s}_{_c}_observed.csv"] = (
            "04_jaccard_heatmaps.py", f"{_s.capitalize()} Jaccard matrix, {_c}.")


def run(schematic):
    for script, extra in RUNS:
        if script == "07_fig_2_1.py" and schematic:
            extra = extra + ["--schematic", schematic]
        cmd = ["uv", "run", script, *extra]
        print("$", " ".join(cmd), flush=True)
        r = subprocess.run(cmd, cwd=HERE)
        if r.returncode:
            sys.exit(f"FAILED: {script} (exit {r.returncode})")


def write_index():
    lines = ["# Chapter 2 outputs", "",
             "Built by `cd vis && uv run 00_build_all.py`. Paths match "
             "Thesis/Chapter_1/figures/ch2/.", "",
             "| File | Script | Content |", "|---|---|---|"]
    for path, (script, desc) in INDEX.items():
        lines.append(f"| `{path}` | `vis/{script}` | {desc} |")
    (OUT / "INDEX.md").write_text("\n".join(lines) + "\n")


def verify():
    present = {str(p.relative_to(OUT)) for p in OUT.rglob("*") if p.is_file()}
    extra, missing = present - set(INDEX), set(INDEX) - present
    for p in sorted(extra):
        print("NOT INDEXED:", p)
    for p in sorted(missing):
        print("MISSING:", p)
    if extra or missing:
        sys.exit("FAILED: figures/ch2 and INDEX disagree")
    print(f"OK: {len(present)} files in {OUT}, all indexed.")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--schematic", default=None,
                    help="Image for Fig. 2.1A (default: 07_fig_2_1.py's; "
                         "'none' for a placeholder).")
    args = ap.parse_args()
    if OUT.exists():
        shutil.rmtree(OUT)
    OUT.mkdir(parents=True)
    run(args.schematic)
    write_index()
    verify()


if __name__ == "__main__":
    main()
