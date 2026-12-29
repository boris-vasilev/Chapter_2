#!/usr/bin/env python
"""Collect the S-LDSC estimates of the four hub-exclusion designs (0, 1, 5,
10 % of knockdowns removed) into data/hub_exclusion/heritability_long.csv.

Each design is read with heritability/01_collect_results.tidy(), so BH-FDR is
within each design as in the main heritability figure, plus log2 enrichment
and its delta-method SE (se(E) / (E ln 2)). The hub lists themselves are
checked against the pipeline by 00_checks.py.
"""

import importlib

import numpy as np
import pandas as pd

from ov_common import DOUT, FOLDER, PCT, VKEYS, ldsc_dir, load_diseases

collect_results = importlib.import_module("01_collect_results")


def heritability(diseases):
    out = []
    for v in VKEYS:
        long, _ = collect_results.tidy(ldsc_dir(FOLDER[v]), diseases)
        long.insert(0, "variant", v)
        long.insert(1, "pct_excluded", PCT[v])
        out.append(long)
    df = pd.concat(out, ignore_index=True)
    pos = df["enrichment"].where(df["enrichment"] > 0)
    df["log2_enrichment"] = np.log2(pos)
    df["log2_enrichment_se"] = df["enrichment_se"] / (pos * np.log(2))
    return df


def main():
    h = heritability(load_diseases())
    h.to_csv(DOUT / "heritability_long.csv", index=False)
    print(f"Wrote {DOUT / 'heritability_long.csv'} ({len(h)} rows)")


if __name__ == "__main__":
    main()
