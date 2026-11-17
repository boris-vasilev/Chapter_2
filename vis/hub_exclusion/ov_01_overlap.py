#!/usr/bin/env python
"""Step 1 numbers: regulator-set overlap between diseases after removing hubs
or the same number of random knockdowns.

For each % removed (0, 1, 5, 10), condition and removal (hub list, or one of
50 seeded random draws of the same number of knockdowns from those with
>= 1 edge), every trait's regulator set is rebuilt on the graph with the
removed knockdowns' rows dropped (ov_common.regulator_set).

  1a  pairwise Jaccard, hub removal                -> data/ov_1a_pairs.csv
  1b  median Jaccard per pair class (IMD-IMD, IMD-control, control-control;
      related-GWAS pairs excluded; pairs with both sets empty skipped)
                                                   -> data/ov_1b_by_removal.csv,
                                                      data/ov_1b_summary.csv
  1c  median regulator-set size, % of the knockdowns with >= 1 edge that
      remain after removal (median over the 18 traits)
                                                   -> data/ov_1c_by_removal.csv,
                                                      data/ov_1c_summary.csv
Random summaries: median over the 50 repeats and the 2.5-97.5 % band.
"""

import itertools

import numpy as np
import pandas as pd

from ov_common import (CONDS, DOUT, PAIR_CLASSES, PCTS, anchors, knockdowns,
                       load_diseases, pair_class, regulator_set, related, removals,
                       studies)


def summarise(df, value, keys):
    hub = df[df.removal == "hub"].set_index(keys)[value].rename("hub")
    r = df[df.removal == "random"].groupby(keys)[value]
    out = pd.concat([hub, r.median().rename("random_median"),
                     r.quantile(0.025).rename("random_q025"),
                     r.quantile(0.975).rename("random_q975")], axis=1)
    return out.reset_index()


def main():
    diseases = load_diseases()
    st = studies()
    pairs = [(a, b, pair_class(diseases, a, b)) for a, b in itertools.combinations(st, 2)
             if not related(a, b)]
    jrows, srows, prow = [], [], []
    for pct in PCTS:
        for c in CONDS:
            n_kd = len(knockdowns(c))
            for kind, rep, removed in removals(pct, c):
                sets = {s: regulator_set(anchors()[s], c, removed) for s in st}
                js = {k: [] for k in PAIR_CLASSES}
                for a, b, k in pairs:
                    u = len(sets[a] | sets[b])
                    if u == 0:
                        continue                      # both empty: skipped
                    j = len(sets[a] & sets[b]) / u
                    js[k].append(j)
                    if kind == "hub":
                        prow.append({"pct_removed": pct, "condition": c, "study_a": a,
                                     "study_b": b, "pair_class": k, "jaccard": j})
                for k in PAIR_CLASSES:
                    jrows.append({"pct_removed": pct, "condition": c, "removal": kind,
                                  "repeat": rep, "pair_class": k, "n_pairs": len(js[k]),
                                  "median_jaccard": float(np.median(js[k]))})
                remain = n_kd - len(removed)
                srows.append({"pct_removed": pct, "condition": c, "removal": kind,
                              "repeat": rep, "n_removed": len(removed),
                              "n_knockdowns_remaining": remain,
                              "median_set_size": float(np.median([len(v) for v in sets.values()])),
                              "median_set_pct": float(np.median(
                                  [100 * len(v) / remain for v in sets.values()]))})
        print(f"{pct} % done", flush=True)
    # related pairs (hub removal) also kept for the heatmap outline
    for pct in PCTS:
        for c in CONDS:
            removed = next(removals(pct, c))[2]
            for a, b in itertools.combinations(st, 2):
                if related(a, b):
                    sa, sb = (regulator_set(anchors()[s], c, removed) for s in (a, b))
                    u = len(sa | sb)
                    prow.append({"pct_removed": pct, "condition": c, "study_a": a,
                                 "study_b": b, "pair_class": "related",
                                 "jaccard": len(sa & sb) / u if u else np.nan})
    j = pd.DataFrame(jrows)
    s = pd.DataFrame(srows)
    pd.DataFrame(prow).to_csv(DOUT / "ov_1a_pairs.csv", index=False)
    j.to_csv(DOUT / "ov_1b_by_removal.csv", index=False)
    s.to_csv(DOUT / "ov_1c_by_removal.csv", index=False)
    j1 = summarise(j, "median_jaccard", ["pct_removed", "condition", "pair_class"])
    j1 = j1.merge(j[j.removal == "hub"][["pct_removed", "condition", "pair_class", "n_pairs"]])
    j1.to_csv(DOUT / "ov_1b_summary.csv", index=False)
    s1 = summarise(s, "median_set_pct", ["pct_removed", "condition"])
    s1.to_csv(DOUT / "ov_1c_summary.csv", index=False)

    pd.set_option("display.width", 200)
    print("\n1b: median Jaccard by pair class (hub vs random: median [95 % band over 50 repeats])")
    t = j1.assign(random=lambda d: d.random_median.round(3).astype(str) + " [" +
                  d.random_q025.round(3).astype(str) + ", " + d.random_q975.round(3).astype(str) + "]")
    print(t[["pct_removed", "condition", "pair_class", "n_pairs", "hub", "random"]]
          .round(3).to_string(index=False))
    print("\n1c: median regulator-set size, % of remaining knockdowns with an effect")
    print(s1.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
