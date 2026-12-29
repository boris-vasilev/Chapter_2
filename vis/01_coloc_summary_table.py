#!/usr/bin/env python
"""Table 2.1 - GWAS traits, CD4+ eQTL studies and number of coloc genes.

One row per disease (display name): ancestry, cases / controls, the number of
CD4+ eQTL studies in which the GWAS signal colocalised with an eQTL
(PP.H4 > 0.8; coloc_dat.tsv is already restricted to CD4, so other cell
types never count), and the number of distinct coloc genes. IMDs first, then
controls, each by coloc gene count (descending). The note on traits from the
same GWAS (sample_group in diseases.csv) is written commented out.

The eQTL study is the suffix of ``blood_cell`` in coloc_dat.tsv
(e.g. ``Th17_UT`` -> ``UT``), so several CD4 subsets from one study count once.

Writes main/table_2_1_traits.tex (a complete table float with caption and
\\label{tab:traits}; needs booktabs and tabularx) and data/table_2_1_traits.csv.
"""

import polars as pl

from common import H4_THRESHOLD, MAIN, load_coloc, load_diseases, write_csv


def main():
    diseases = load_diseases()
    h4 = (
        load_coloc()
        .filter(pl.col("H4") > H4_THRESHOLD, pl.col("imd").is_in(list(diseases.index)))
        .with_columns(pl.col("blood_cell").str.extract(r"_([^_]+)$").alias("eqtl_key"))
    )
    per_study = h4.group_by("imd").agg(
        pl.col("Gene_id").n_unique().alias("n_coloc_genes"),
        pl.col("eqtl_key").n_unique().alias("n_eqtl_studies"),
    ).to_pandas().set_index("imd")

    tab = diseases.join(per_study, how="left").fillna(
        {"n_coloc_genes": 0, "n_eqtl_studies": 0})
    # IMDs first, then controls; each block by coloc genes (descending).
    tab = tab.reset_index().sort_values(["group", "n_coloc_genes", "display_name"],
                                        ascending=[True, False, True])
    cols = {"display_name": "Disease", "group": "Class", "ancestry": "Ancestry",
            "cite_key": "GWAS cite key", "n_cases": "N cases", "n_controls": "N controls",
            "n_eqtl_studies": "CD4+ eQTL studies",
            "n_coloc_genes": f"Coloc genes (PP.H4 > {H4_THRESHOLD})"}
    out = tab[list(cols)].rename(columns=cols)
    out["Class"] = out["Class"].astype(str)
    write_csv(out, "table_2_1_traits.csv")

    shared = (tab.dropna(subset=["sample_group"]).groupby("sample_group", sort=False)
              .display_name.apply(list))
    footnote = ("Traits from the same GWAS share samples: " + "; ".join(
        f"{', '.join(names)} (\\cite{{{key}}})" for key, names in shared.items()) + ".")

    def tex(v):
        return str(v).replace("&", r"\&").replace("_", r"\_").replace("%", r"\%")

    # The tabularx fits \linewidth (Disease absorbs the slack); IMD / control
    # is shown as group rows, not a column.
    group_title = {"IMD": "Immune-mediated diseases", "non-IMD": "Non-IMD controls"}
    num = ["n_cases", "n_controls", "n_eqtl_studies", "n_coloc_genes"]
    lines = [
        r"\begin{table}[tbp]",
        r"\centering",
        r"\vspace{4pt}",
        r"\small",
        r"\setlength{\tabcolsep}{4pt}",
        r"\begin{tabularx}{\linewidth}{@{}>{\raggedright\arraybackslash}X l r r r r@{}}",
        r"\toprule",
        r"Disease & Ancestry & Cases & Controls & CD4$^+$ eQTL & Coloc \\",
        r" & & & & studies & genes \\",
        r"\midrule",
    ]
    prev = None
    for r in tab.itertuples(index=False):
        g = str(r.group)
        if g != prev:
            if prev is not None:
                lines.append(r"\addlinespace")
            lines.append(rf"\multicolumn{{6}}{{@{{}}l}}{{\textit{{{group_title[g]}}}}} \\")
            prev = g
        cells = [tex(r.display_name), tex(r.ancestry)] + [f"{int(getattr(r, c)):,}" for c in num]
        lines.append(" & ".join(cells) + r" \\")
    lines += [
        r"\bottomrule",
        r"\end{tabularx}",
        r"\par\smallskip",
        r"% {\footnotesize\raggedright " + footnote + r"\par}",
        r"\caption[GWAS traits and colocalised genes]{\textbf{GWAS traits and colocalised "
        r"genes from \citealt{reales_design_2026}.} For each disease: ancestry, numbers of "
        r"cases and controls, the number of CD4$^+$ T-cell eQTL studies in which the GWAS "
        r"signal colocalised with an eQTL (PP.H4 $>$ " + f"{H4_THRESHOLD}" + r"), and the "
        r"number of colocalised genes (anchors) across those studies. Immune-mediated "
        r"diseases are listed first, then non-IMD controls, each by number of colocalised "
        r"genes.}",
        r"\label{tab:traits}",
        r"\end{table}",
    ]
    MAIN.mkdir(parents=True, exist_ok=True)
    (MAIN / "table_2_1_traits.tex").write_text("\n".join(lines))
    print(out.to_string(index=False))
    print(f"Wrote {MAIN / 'table_2_1_traits.tex'}")


if __name__ == "__main__":
    main()
