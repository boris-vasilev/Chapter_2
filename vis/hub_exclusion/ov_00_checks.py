#!/usr/bin/env python
"""Step 0 checks for the hub-removal overlap analysis. Exits non-zero if any fails.

Hub lists come only from hubs_0.90-0.95-0.99.csv (CSD3, from the h5ad).
  A. 0.99 and 0.95 lists equal the hubannot run's hubs.csv exactly.
  B. The 0.90 list contains every knockdown in deg0 DE_results.csv that is
     absent from hub0.90 DE_results.csv; any extra hub has zero edges in deg0.
  C. Nested: 0.99 within 0.95 within 0.90, every condition.
  D. Regulator sets rebuilt at 0 % equal deg0 gene_sets/ as sets.
Sizes and implied cut-offs are printed per condition x quantile: the cut-off
lies in [largest n_total_de_genes among deg0 knockdowns not on the list,
smallest n_total_de_genes on the list). Cross-check only (not a failure):
where hub_mask on the supplementary-table population differs from the file.
DE_results_check.csv vs deg0 DE_results.csv was checked separately
(compare_to_reference.py --de and sorted-row byte comparison).

Writes data/ov_checks.csv, ov_hub_lists.csv, ov_hub_cutoffs.csv, ov_hub_crosscheck.csv.
"""

import sys

import pandas as pd
import polars as pl

from ov_common import (CONDS, DEG0_DIR, DOUT, HUB090_DE, HUBANNOT_CSV, QUANTILES,
                       anchors, hub_lists, knockdowns, regulator_set, studies,
                       suppl_hub_lists)


def main():
    DOUT.mkdir(parents=True, exist_ok=True)
    hubs = hub_lists()
    de = pl.read_csv(DEG0_DIR / "DE_results.csv",
                     columns=["culture_condition", "cis_ensg", "cis_gene", "n_total_de_genes"]
                     ).unique(["culture_condition", "cis_ensg"])
    supp = pl.read_csv(hubs_suppl_path(), infer_schema_length=100000)
    sym = dict(supp.select("target_contrast", "target_contrast_gene_name").iter_rows())
    sym.update(dict(de.select("cis_ensg", "cis_gene").iter_rows()))
    ndeg = {(c, g): n for c, g, n in supp.select(
        "culture_condition", "target_contrast", "n_total_de_genes").iter_rows()}
    ndeg.update({(c, g): n for c, g, _, n in de.iter_rows()})
    name = lambda gs: sorted(sym.get(g, g) for g in gs)  # noqa: E731

    pd.DataFrame([{"pct_removed": p, "quantile": QUANTILES[p], "condition": c, "cis_ensg": g,
                   "gene": sym.get(g, g), "n_total_de_genes": ndeg.get((c, g)),
                   "has_edge": g in set(knockdowns(c))}
                  for p in QUANTILES for c in CONDS for g in sorted(hubs[p][c])]
                 ).to_csv(DOUT / "ov_hub_lists.csv", index=False)

    rows = []
    ref = pl.read_csv(HUBANNOT_CSV)
    for pct in (1, 5):
        q = QUANTILES[pct]
        for c in CONDS:
            pipe = set(ref.filter((pl.col("quantile") - q).abs() < 1e-9,
                                  pl.col("culture_condition") == c)["cis_ensg"])
            mine = set(hubs[pct][c])
            rows.append({"check": f"A: q={q} == hubannot hubs.csv", "condition": c,
                         "pass": pipe == mine,
                         "detail": f"hubannot {len(pipe)}, file {len(mine)}; only hubannot "
                                   f"{name(pipe - mine)}; only file {name(mine - pipe)}"})

    d9 = pl.read_csv(HUB090_DE, columns=["culture_condition", "cis_ensg"]).unique()
    for c in CONDS:
        k0 = set(knockdowns(c))
        k9 = set(d9.filter(pl.col("culture_condition") == c)["cis_ensg"])
        removed, h = k0 - k9, set(hubs[10][c])
        extras = h - removed
        rows.append({"check": "B: q=0.90 vs hub0.90 DE_results", "condition": c,
                     "pass": removed <= h and not (extras & k0),
                     "detail": f"removed by pipeline {len(removed)}, list {len(h)}; removed "
                               f"but not listed {name(removed - h)}; extras with edges "
                               f"{name(extras & k0)}; extras without edges {len(extras - k0)}"})

    for c in CONDS:
        a, b, d = hubs[1][c], hubs[5][c], hubs[10][c]
        rows.append({"check": "C: nested 0.99 ⊂ 0.95 ⊂ 0.90", "condition": c,
                     "pass": a <= b <= d,
                     "detail": f"0.99 not in 0.95: {name(a - b)}; 0.95 not in 0.90: {name(b - d)}"})

    from common import load_gene_sets
    gs = load_gene_sets(DEG0_DIR / "gene_sets")
    bad = [(s, c) for s in studies() for c in CONDS
           if regulator_set(anchors()[s], c) != gs[(s, c, "regulators_H4")]]
    rows.append({"check": "D: 0 % regulator sets == deg0 gene_sets", "condition": "all",
                 "pass": not bad, "detail": f"{len(studies()) * len(CONDS)} sets; mismatches {bad}"})

    # Sizes and implied cut-offs (cut-off c: hub iff n > c).
    cut = []
    for p in QUANTILES:
        for c in CONDS:
            h = hubs[p][c]
            on = [ndeg[(c, g)] for g in h if (c, g) in ndeg]
            off = [n for g, n in ((g, ndeg.get((c, g))) for g in knockdowns(c))
                   if g not in h and n is not None]
            cut.append({"quantile": QUANTILES[p], "pct_removed": p, "condition": c,
                        "n_hubs": len(h), "n_hubs_with_edges": len(h & set(knockdowns(c))),
                        "min_n_degs_listed": min(on), "max_n_degs_not_listed": max(off),
                        "implied_cutoff": f"[{max(off)}, {min(on)})"})
    cut = pd.DataFrame(cut)
    cut.to_csv(DOUT / "ov_hub_cutoffs.csv", index=False)

    cross = []
    sup = suppl_hub_lists()
    for p in QUANTILES:
        for c in CONDS:
            a, b = set(hubs[p][c]), set(sup[p][c])
            cross.append({"quantile": QUANTILES[p], "condition": c, "file": len(a),
                          "suppl_table": len(b), "only_file": "; ".join(
                              f"{sym.get(g, g)} ({ndeg.get((c, g))})" for g in sorted(a - b)),
                          "only_suppl_table": "; ".join(
                              f"{sym.get(g, g)} ({ndeg.get((c, g))})" for g in sorted(b - a))})
    cross = pd.DataFrame(cross)
    cross.to_csv(DOUT / "ov_hub_crosscheck.csv", index=False)

    df = pd.DataFrame(rows)
    df.to_csv(DOUT / "ov_checks.csv", index=False)
    for _, r in df.iterrows():
        print(f"[{'PASS' if r['pass'] else 'FAIL'}] {r['check']} ({r['condition']}): {r['detail']}")
    print("\nSizes and implied cut-offs (hub iff n_total_de_genes > cut-off):")
    print(cut.to_string(index=False))
    print("\nCross-check, supplementary-table hub_mask vs file (n_total_de_genes in brackets):")
    print(cross.to_string(index=False))
    if not df["pass"].all():
        sys.exit("Step 0 check failed")


def hubs_suppl_path():
    from ov_common import DATA
    return DATA / "DE_stats.suppl_table.csv"


if __name__ == "__main__":
    main()
