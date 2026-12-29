#!/usr/bin/env python
"""Step 2 numbers: how much of each trait's real regulator set the matched
pseudo-anchor regulator sets recover, after removing hubs or random knockdowns.

For each trait x condition x % removed x removal, the removal is applied to
the graph before both the real anchors and each of the 200 pseudo-anchor sets
(results/pseudo_anchor_sets/<deg0>/<study>/perm<P>/gene_sets/*_H4_genes.txt)
are expanded to regulator sets. Recovery = |pseudo regulators & real
regulators| / |real regulators| (pcommon.recovery's definition). Removing a
knockdown's rows only takes it out of every regulator set, so each set is
expanded once on the full graph and the removed knockdowns are subtracted.
Real sets that are empty after removal give no value (n reported).

  per trait: hub = median and 2.5-97.5 % range over the 200 permutations;
             random = per repeat the median over permutations, then the median
             and 2.5-97.5 % band over the 50 repeats      -> data/ov_2_trait.csv
  per group (IMD, control): hub = median over traits of the per-trait median;
             random = the same per repeat, median and band over repeats
                                                           -> data/ov_2_group.csv
Checks: the pseudo-anchor regulators_H4 files equal the re-expansion at 0 %;
at 0 % AITD and COA match Fig. 5C (pcommon.recovery on the reference
permutation runs), draw by draw. Writes data/ov_2_checks.csv.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

from ov_common import (CONDS, DOUT, PCTS, PSEUDO_DIR, anchors, knockdowns,
                       load_diseases, regulator_set, removals, studies)

N_PERM = 200


def read_set(p):
    return {x.strip() for x in open(p) if x.strip()}


def main():
    diseases = load_diseases()
    trait_rows, rep_rows, checks, hub_perm = [], [], [], []
    file_mismatch = []
    for c in CONDS:
        kd = knockdowns(c)
        idx = {g: i for i, g in enumerate(kd)}
        vec = lambda genes: np.isin(np.arange(len(kd)), [idx[g] for g in genes])  # noqa: E731
        rem = {(pct, kind, rep): vec(r) for pct in PCTS for kind, rep, r in removals(pct, c)}
        for s in studies():
            real = vec(regulator_set(anchors()[s], c))
            pseudo = np.zeros((N_PERM, len(kd)), bool)
            for p in range(1, N_PERM + 1):
                d = PSEUDO_DIR / s / f"perm{p}" / "gene_sets"
                reg = regulator_set(read_set(d / f"{s}_{c}_H4_genes.txt"), c)
                if reg != read_set(d / f"{s}_{c}_regulators_H4.txt"):
                    file_mismatch.append((s, c, p))
                pseudo[p - 1] = vec(reg)
            both = pseudo & real
            for (pct, kind, rep), x in rem.items():
                denom = (real & ~x).sum()
                frac = (both & ~x).sum(1) / denom if denom else np.full(N_PERM, np.nan)
                if kind == "hub":
                    trait_rows.append({"condition": c, "study": s, "pct_removed": pct,
                                       "n_real": int(denom), "hub_median": np.median(frac),
                                       "hub_q025": np.quantile(frac, 0.025),
                                       "hub_q975": np.quantile(frac, 0.975)})
                    if pct == 0:
                        hub_perm += [{"study": s, "condition": c, "draw": p + 1, "frac": f}
                                     for p, f in enumerate(frac)]
                else:
                    rep_rows.append({"condition": c, "study": s, "pct_removed": pct,
                                     "repeat": rep, "median": np.median(frac)})
        print(f"{c} done", flush=True)

    t = pd.DataFrame(trait_rows)
    r = pd.DataFrame(rep_rows)
    rg = r.groupby(["condition", "study", "pct_removed"])["median"]
    t = t.merge(pd.concat([rg.median().rename("random_median"),
                           rg.quantile(0.025).rename("random_q025"),
                           rg.quantile(0.975).rename("random_q975")], axis=1).reset_index())
    t["group"] = t.study.map(lambda s: "IMD" if diseases.loc[s, "group"] == "IMD" else "control")
    t["trait"] = t.study.map(diseases["abbrev"])
    t.to_csv(DOUT / "ov_2_trait.csv", index=False)

    r["group"] = r.study.map(lambda s: "IMD" if diseases.loc[s, "group"] == "IMD" else "control")
    per_rep = r.groupby(["condition", "group", "pct_removed", "repeat"])["median"].median()
    g = per_rep.groupby(["condition", "group", "pct_removed"])
    grp = pd.concat([
        t.groupby(["condition", "group", "pct_removed"]).hub_median.median().rename("hub"),
        t.groupby(["condition", "group", "pct_removed"]).hub_median.count().rename("n_traits"),
        g.median().rename("random_median"), g.quantile(0.025).rename("random_q025"),
        g.quantile(0.975).rename("random_q975")], axis=1).reset_index()
    grp.to_csv(DOUT / "ov_2_group.csv", index=False)

    # Checks
    checks.append({"check": "pseudo regulators_H4 files == re-expansion at 0 %",
                   "pass": not file_mismatch,
                   "detail": f"{len(studies()) * 3 * N_PERM} files; mismatches {file_mismatch[:5]}"})
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "permutation"))
    import pcommon
    hp = pd.DataFrame(hub_perm)
    for c in CONDS:
        ref = pcommon.recovery(c).to_pandas()   # PERM_DIR == PERM_REF
        if ref.empty:
            continue
        inv = {v: k for k, v in pcommon.STUDY_SHORT.items()}
        for short, gref in ref.groupby("study"):
            s = inv[short]
            mine = hp[(hp.study == s) & (hp.condition == c)].set_index("draw").frac
            ref_frac = gref.set_index("draw").reg_overlap_frac_of_real
            common = ref_frac.index.intersection(mine.index)
            ok = len(common) == len(ref_frac) and np.allclose(mine[common], ref_frac[common])
            checks.append({"check": f"0 % recovery == Fig. 5C (pcommon.recovery) {short} {c}",
                           "pass": bool(ok),
                           "detail": f"{len(common)} draws; median here {mine.median():.4f}, "
                                     f"Fig. 5C {ref_frac.median():.4f}; max |diff| "
                                     f"{np.abs(mine[common] - ref_frac[common]).max():.2e}"})
    ck = pd.DataFrame(checks)
    ck.to_csv(DOUT / "ov_2_checks.csv", index=False)
    for _, x in ck.iterrows():
        print(f"[{'PASS' if x['pass'] else 'FAIL'}] {x['check']}: {x['detail']}")

    pd.set_option("display.width", 200)
    print("\n2: median recovery over traits (hub vs random: median [95 % band over 50 repeats])")
    print(grp.assign(random=lambda d: d.random_median.round(3).astype(str) + " [" +
                     d.random_q025.round(3).astype(str) + ", " + d.random_q975.round(3).astype(str) + "]")
          [["condition", "group", "pct_removed", "n_traits", "hub", "random"]].round(3)
          .to_string(index=False))
    if not ck["pass"].all():
        sys.exit("Step 2 check failed")


if __name__ == "__main__":
    main()
