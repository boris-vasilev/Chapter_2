"""Check (not a poster panel): cross-trait regulator overlap among pseudo-anchor expansions.

For every pair of traits (i, j) and condition, the Jaccard index between the
regulator sets of trait i's pseudo-anchor draw k and trait j's draw k
(k = 1..200), compared with the observed Jaccard between the real regulator
sets. If random property-matched anchors overlap as much as the real ones,
cross-trait sharing is a property of the anchors' expression / degree, not of
the diseases.

Draw k uses the same random stream for every trait (seed = 42 + k and the
condition only; nf_ldsc_permutation/bin/matching.py perm_rng), so traits that
share anchors can draw identical pseudo-anchors. A second scheme pairs trait i
draw k with trait j draw k+1 (independent streams) as a control.

Inputs:
  results/pseudo_anchor_sets/<deg0>/<study>/perm<k>/gene_sets/<study>_<cond>_regulators_H4.txt
  figures/ch2/data/hub_exclusion/ov_1a_pairs.csv  (observed Jaccard and pair class,
      all knockdowns kept; same pair set as panel G: 61 IMD-IMD pairs)
Output: out/checks/pseudo_jaccard_summary.csv (+ printed table).
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import poster_style as ps  # noqa: E402

PSEUDO = ps.ROOT / "results" / "pseudo_anchor_sets" / ps.DEG0
N = 200
CLASSES = ["IMD–IMD", "IMD–control", "control–control"]


def read(p):
    return frozenset(x.strip() for x in open(p) if x.strip())


def jaccard(a, b):
    u = len(a | b)
    return len(a & b) / u if u else np.nan


def main():
    obs = pd.read_csv(ps.HX / "ov_1a_pairs.csv").query("pct_removed == 0 and pair_class in @CLASSES")
    # observed values must match the real deg0 gene sets
    real = lambda s, c: read(ps.LDSC / "gene_sets" / f"{s}_{c}_regulators_H4.txt")
    for r in obs.sample(20, random_state=0).itertuples():
        assert np.isclose(jaccard(real(r.study_a, r.condition), real(r.study_b, r.condition)), r.jaccard)

    studies = sorted(set(obs.study_a) | set(obs.study_b))
    sets = {(s, c, k): read(PSEUDO / s / f"perm{k}" / "gene_sets" / f"{s}_{c}_regulators_H4.txt")
            for s in studies for c in ps.CONDS for k in range(1, N + 1)}

    rows = []
    for r in obs.itertuples():
        for scheme, shift in [("same draw", 0), ("draw k vs k+1", 1)]:
            js = [jaccard(sets[(r.study_a, r.condition, k)],
                          sets[(r.study_b, r.condition, (k - 1 + shift) % N + 1)]) for k in range(1, N + 1)]
            rows += [dict(condition=r.condition, pair_class=r.pair_class, a=r.study_a, b=r.study_b,
                          scheme=scheme, draw=k, pseudo=j, observed=r.jaccard) for k, j in enumerate(js, 1)]
    df = pd.DataFrame(rows)

    out = []
    for (c, k, sch), g in df.groupby(["condition", "pair_class", "scheme"]):
        per_draw = g.groupby("draw").pseudo.median()       # median over pairs, per draw
        obs_med = g.drop_duplicates(["a", "b"]).observed.median()
        per_pair = g.groupby(["a", "b"]).agg(p=("pseudo", "mean"), o=("observed", "first"))
        out.append(dict(condition=c, pair_class=k, scheme=sch, n_pairs=len(per_pair),
                        observed_median=obs_med, pseudo_median=per_draw.median(),
                        pseudo_q025=per_draw.quantile(0.025), pseudo_q975=per_draw.quantile(0.975),
                        ratio_pseudo_to_observed=per_draw.median() / obs_med,
                        frac_draws_ge_observed=(per_draw >= obs_med).mean(),
                        frac_pairs_observed_gt_pseudo_mean=(per_pair.o > per_pair.p).mean()))
    out = pd.DataFrame(out)
    out["condition"] = pd.Categorical(out.condition, ps.CONDS)
    out["pair_class"] = pd.Categorical(out.pair_class, CLASSES)
    out = out.sort_values(["scheme", "pair_class", "condition"])
    (ps.OUT / "checks").mkdir(parents=True, exist_ok=True)
    out.to_csv(ps.OUT / "checks" / "pseudo_jaccard_summary.csv", index=False)
    print(out.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
