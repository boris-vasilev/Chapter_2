#!/usr/bin/env python
"""fig_h3_hub_annotation - does adding a hub annotation to the S-LDSC fit
change regulator-set tau*, and are regulator sets enriched for big hubs?

Three joint per-condition fits (baselineLD + anchors + regulators + targets):
  baseline       results/ldsc/<deg0>
  single hub     <deg0>_hubannot0.95            + one annotation: top 5 % hubs
  nested hubs    <deg0>_hubannot0.95-0.975-0.99 + top 5 / 2.5 / 1 % hubs
read from build/<variant>/heritability/heritability_long.csv
(vis/heritability/01_collect_results.py).

  A. Per-trait regulator tau*, mean over the conditions fitted in all three
     variants; one line per trait across the three models. Thick lines: median
     over IMDs / controls. Faint horizontal lines: the pre-specified IMD-median
     thresholds 0.10 and 0.15.
  B. tau* of the hub annotation (single-hub model), mean over fitted
     conditions, per trait. Strip plot with medians. Same gene set in every
     trait.
  C. Per trait x condition: median DEG count (n_total_de_genes) of the top 5 %
     hubs inside the deg0 regulator set / median of the hubs outside it.
  D. AITD and COA (the 5 matched-null runs): median DEG count of the top 5 %
     hubs in the real regulator set vs the 200 pseudo-anchor regulator sets
     (results/ldsc_permutation/<deg0>_bins4-5_knn20_seed42). Styled as Fig. 5B.
     Empirical p = (1 + #null >= real) / (n + 1); percentile = % null <= real.

Hub lists: results/hub_lists/hub_lists/hubs_0.90-0.95-0.99.csv (0.95, 0.99)
and the nested run's hubs.csv (0.975). DEG counts: n_total_de_genes in the
deg0 DE_results.csv, i.e. the pipeline's population restricted to
knockdowns with >= 1 edge (every hub has >= 1 edge; checked).

Writes figures/hub_exclusion/fig_h3_hub_annotation_full.{pdf,png} (A-D),
figures/hub_exclusion/fig_h3_hub_annotation.{pdf,png} (supplementary, single
column: panel A without the threshold lines) and
figures/hub_exclusion/data/h3_*.csv.

  cd vis/hub_exclusion && uv run fig_h3_hub_annotation.py
"""

import sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import polars as pl
from matplotlib.lines import Line2D
from scipy.stats import wilcoxon

from ov_common import (CONDS, DEG0, DEG0_DIR, DOUT, HUBANNOT_CSV, HUBS_CSV, OUT,
                       PERM_REF, ROOT, load_diseases)
from common import (COND_SHORT, GROUP_COLORS, PRINT_W, PT, axes_in, panel_label,
                    print_style, save)

MODELS = {"baseline": DEG0, "single": DEG0 + "_hubannot0.95",
          "nested": DEG0 + "_hubannot0.95-0.975-0.99"}
MODEL_LABEL = {"baseline": "Baseline", "single": "+ hubs\n(top 5 %)",
               "nested": "+ nested hubs\n(5 / 2.5 / 1 %)"}
THRESHOLDS = [0.10, 0.15]
CTRL = "#b5b4af"
IMD = GROUP_COLORS["IMD"]
REG_BLUE = "#0072B2"                      # Fig. 5 regulator colour
RUNS = [("AITD_Saevarsdottir_32581359_1", "Rest"),
        ("AITD_Saevarsdottir_32581359_1", "Stim8hr"),
        ("AITD_Saevarsdottir_32581359_1", "Stim48hr"),
        ("ASTCO_Ferreira_30929738_1", "Rest"),
        ("ASTCO_Ferreira_30929738_1", "Stim48hr")]
N_PERM = 200


def grp(diseases, s):
    return "IMD" if diseases.loc[s, "group"] == "IMD" else "control"


def read_set(p):
    return {x.strip() for x in open(p) if x.strip()}


# ---- data -------------------------------------------------------------------

def long_tables():
    out = {}
    for m, v in MODELS.items():
        p = ROOT / "build" / v / "heritability" / "heritability_long.csv"
        if not p.exists():
            sys.exit(f"Missing {p}: run CH2_VARIANT={v} uv run "
                     "vis/heritability/01_collect_results.py")
        out[m] = pd.read_csv(p)
    return out


def flag_missing(L, diseases):
    """Regulator cells fitted in some variants but not others, and every
    non-fitted cell, per variant."""
    st = pd.concat([L[m][L[m].annot == "regulators_H4"]
                    .set_index(["study", "condition"]).status.rename(m) for m in MODELS], axis=1)
    st = st.fillna("absent")
    fitted = st == "fitted"
    mixed = st[fitted.any(axis=1) & ~fitted.all(axis=1)]
    never = st[~fitted.any(axis=1)]
    print("\n== Regulator cells fitted in some variants but not all (excluded from A):")
    for (s, c), r in mixed.iterrows():
        print(f"  {diseases.loc[s, 'abbrev']:9s} {c:9s} " +
              ", ".join(f"{m}: {r[m]}" for m in MODELS))
    print("== Regulator cells not fitted in any variant:")
    for (s, c), r in never.iterrows():
        print(f"  {diseases.loc[s, 'abbrev']:9s} {c:9s} " +
              ", ".join(f"{m}: {r[m]}" for m in MODELS))
    hb = L["single"][L["single"].annot == "hubs"].set_index(["study", "condition"]).status
    print("== Hub annotation (single-hub model) not fitted:")
    for (s, c), x in hb[hb != "fitted"].items():
        print(f"  {diseases.loc[s, 'abbrev']:9s} {c:9s} {x}")
    return st, fitted.all(axis=1)


def panel_a_table(L, common_cells, diseases):
    rows = []
    cells = common_cells[common_cells].index
    for m in MODELS:
        r = L[m][L[m].annot == "regulators_H4"].set_index(["study", "condition"])
        r = r.loc[r.index.intersection(cells)]
        for s, g in r.groupby(level=0):
            rows.append({"study": s, "abbrev": diseases.loc[s, "abbrev"],
                         "group": grp(diseases, s), "model": m,
                         "n_conditions": len(g),
                         "conditions": ";".join(g.index.get_level_values(1)),
                         "mean_tau_star": g.tau_star.mean()})
    return pd.DataFrame(rows)


def panel_b_table(L, diseases):
    h = L["single"]
    h = h[(h.annot == "hubs") & (h.status == "fitted")]
    return pd.DataFrame([{"study": s, "abbrev": diseases.loc[s, "abbrev"],
                          "group": grp(diseases, s), "n_conditions": len(g),
                          "conditions": ";".join(g.condition),
                          "mean_tau_star": g.tau_star.mean(),
                          "mean_tau_star_se": g.tau_star_se.mean()}
                         for s, g in h.groupby("study")])


def hub_tables():
    h = pd.read_csv(HUBS_CSV)
    n = pd.read_csv(HUBANNOT_CSV)
    hubs = {(c, q): set(h[(h.culture_condition == c) & np.isclose(h["quantile"], q)].cis_ensg)
            for c in CONDS for q in (0.90, 0.95, 0.99)}
    for c in CONDS:
        hubs[(c, 0.975)] = set(n[(n.culture_condition == c) &
                                 np.isclose(n["quantile"], 0.975)].cis_ensg)
    deg = (pl.read_csv(DEG0_DIR / "DE_results.csv",
                       columns=["culture_condition", "cis_ensg", "n_total_de_genes"])
           .unique(["culture_condition", "cis_ensg"]).to_pandas())
    degs = {c: deg[deg.culture_condition == c].set_index("cis_ensg").n_total_de_genes
            for c in CONDS}
    print("\n== Hub lists and DEG counts")
    ok = True
    for c in CONDS:
        n95, n975, n99 = hubs[(c, 0.95)], hubs[(c, 0.975)], hubs[(c, 0.99)]
        nested = n99 <= n975 <= n95
        nested_95 = set(n[(n.culture_condition == c) & np.isclose(n["quantile"], 0.95)].cis_ensg)
        same = nested_95 == n95
        have = n95 <= set(degs[c].index)
        d = degs[c]
        gap = d[list(n95)].min() > d.drop(list(n95)).max()
        print(f"  {c:9s} hubs 5 % {len(n95)}, 2.5 % {len(n975)}, 1 % {len(n99)}; nested "
              f"{'PASS' if nested else 'FAIL'}; nested-run 0.95 == hub file "
              f"{'PASS' if same else 'FAIL'}; DEG count for every hub "
              f"{'PASS' if have else 'FAIL'}; min hub DEGs {d[list(n95)].min()} > max "
              f"non-hub {d.drop(list(n95)).max()} {'PASS' if gap else 'FAIL'}")
        ok &= nested and same and have and gap
    if not ok:
        sys.exit("Hub list check failed")
    return hubs, degs


def panel_c_table(hubs, degs, diseases):
    gs = DEG0_DIR / "gene_sets"
    rows = []
    for s in diseases.index:
        for c in CONDS:
            p = gs / f"{s}_{c}_regulators_H4.txt"
            if not p.exists():
                continue
            reg = read_set(p)
            h = hubs[(c, 0.95)]
            inn, out = list(h & reg), list(h - reg)
            mi = degs[c][inn].median() if inn else np.nan
            mo = degs[c][out].median() if out else np.nan
            rows.append({"study": s, "abbrev": diseases.loc[s, "abbrev"],
                         "group": grp(diseases, s), "condition": c, "n_regulators": len(reg),
                         "n_hubs_in": len(inn), "n_hubs_out": len(out),
                         "median_degs_in": mi, "median_degs_out": mo, "ratio": mi / mo})
    return pd.DataFrame(rows)


def panel_d_table(hubs, degs, diseases):
    rows, null_rows = [], []
    for s, c in RUNS:
        h, d = hubs[(c, 0.95)], degs[c]
        med = lambda reg: d[list(h & reg)].median() if h & reg else np.nan  # noqa: E731
        real = med(read_set(DEG0_DIR / "gene_sets" / f"{s}_{c}_regulators_H4.txt"))
        null = np.array([med(read_set(PERM_REF / s / f"perm{p}" / "gene_sets" /
                                      f"{s}_{c}_regulators_H4.txt"))
                         for p in range(1, N_PERM + 1)])
        ok = null[~np.isnan(null)]
        null_rows += [{"study": s, "condition": c, "perm": p + 1, "median_degs": v}
                      for p, v in enumerate(null)]
        rows.append({"study": s, "abbrev": diseases.loc[s, "abbrev"], "condition": c,
                     "real": real, "n_null": ok.size, "n_null_no_hubs": int(np.isnan(null).sum()),
                     "null_median": np.median(ok), "null_q025": np.quantile(ok, 0.025),
                     "null_q975": np.quantile(ok, 0.975),
                     "percentile": 100 * np.mean(ok <= real),
                     "empirical_p": (1 + np.sum(ok >= real)) / (ok.size + 1)})
    return pd.DataFrame(rows), pd.DataFrame(null_rows)


# ---- panels -----------------------------------------------------------------

def spread(y, gap):
    o = np.argsort(y)
    ys = np.asarray(y, float)[o].copy()
    for k in range(1, len(ys)):
        ys[k] = max(ys[k], ys[k - 1] + gap)
    ys += (np.asarray(y, float)[o] - ys).mean()
    out = np.empty_like(ys)
    out[o] = ys
    return out


def draw_a(ax, a, thresholds=True, label_fs=PT["tick"] - 1.5, gap=0.04):
    xs = range(len(MODELS))
    w = a.pivot(index="study", columns="model", values="mean_tau_star")[list(MODELS)]
    g = a.drop_duplicates("study").set_index("study")
    for t in (THRESHOLDS if thresholds else []):
        ax.axhline(t, color=IMD, lw=0.6, alpha=0.3, zorder=0)
    ax.axhline(0, color="#9a9994", lw=0.5, zorder=0)
    for s, r in w.iterrows():
        imd = g.loc[s, "group"] == "IMD"
        ax.plot(xs, r.values, color=IMD if imd else CTRL, lw=0.5, alpha=0.75 if imd else 1,
                marker="o", ms=2, zorder=2 if imd else 1)
    for grp_, col in [("IMD", IMD), ("control", "#8a8985")]:
        med = w[g.loc[w.index, "group"] == grp_].median()
        ax.plot(xs, med.values, color=col, lw=2.0, zorder=3, solid_capstyle="round")
    lo, hi = ax.get_ylim()
    ly = spread(w["nested"].values, gap * (hi - lo))
    for (s, v), y in zip(w["nested"].items(), ly):
        imd = g.loc[s, "group"] == "IMD"
        ax.plot([len(MODELS) - 1 + 0.04, len(MODELS) - 1 + 0.14], [v, y], color="#c9c8c3",
                lw=0.3, clip_on=False)
        ax.text(len(MODELS) - 1 + 0.17, y, g.loc[s, "abbrev"], va="center",
                fontsize=label_fs, color=IMD if imd else "#8a8985")
    ax.set_xticks(list(xs))
    ax.set_xticklabels([MODEL_LABEL[m] for m in MODELS], fontsize=PT["tick"] - 0.5)
    ax.set_xlim(-0.2, len(MODELS) - 1 + 0.2)
    ax.set_ylabel("Regulator τ*, mean over conditions")


def strip(ax, df, col, rng):
    for i, (g, colr) in enumerate([("IMD", IMD), ("control", CTRL)]):
        v = df[df.group == g][col].dropna()
        x = i + rng.uniform(-0.15, 0.15, len(v))
        ax.scatter(x, v, s=9, color=colr, lw=0, zorder=2)
        ax.plot([i - 0.28, i + 0.28], [v.median()] * 2, color="#0b0b0b", lw=1.0, zorder=3)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["IMD", "Control"])
    ax.set_xlim(-0.55, 1.55)


def draw_d(ax, d, diseases):
    n = len(d)
    for i, r in enumerate(d.itertuples()):
        ax.plot([r.null_q025, r.null_q975], [i, i], color="#d0d0d0", lw=3.2,
                solid_capstyle="butt", zorder=1)
        ax.plot([r.null_median] * 2, [i - 0.3, i + 0.3], color="#6e6e6e", lw=0.9, zorder=2)
        filled = r.empirical_p < 0.05
        ax.plot(r.real, i, "o", ms=4, mec=REG_BLUE, mew=1.0,
                mfc=REG_BLUE if filled else "white", zorder=3)
        ax.text(-0.02, i, f"{diseases.loc[r.study, 'abbrev']}, {COND_SHORT[r.condition]}",
                transform=ax.get_yaxis_transform(), ha="right", va="center",
                fontsize=PT["tick"])
    ax.set_ylim(n - 0.4, -0.6)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.xaxis.set_major_locator(plt.MaxNLocator(5))
    ax.set_xlabel("Median DEG count of hubs in regulator set")


# ---- main -------------------------------------------------------------------

def main():
    diseases = load_diseases()
    L = long_tables()
    status, common_cells = flag_missing(L, diseases)
    a = panel_a_table(L, common_cells, diseases)
    b = panel_b_table(L, diseases)
    hubs, degs = hub_tables()
    c = panel_c_table(hubs, degs, diseases)
    d, dnull = panel_d_table(hubs, degs, diseases)
    status.reset_index().to_csv(DOUT / "h3_regulator_status.csv", index=False)
    a.to_csv(DOUT / "h3a_tau_star_by_model.csv", index=False)
    b.to_csv(DOUT / "h3b_hub_tau_star.csv", index=False)
    c.to_csv(DOUT / "h3c_hub_deg_ratio.csv", index=False)
    d.to_csv(DOUT / "h3d_hub_deg_null.csv", index=False)
    dnull.to_csv(DOUT / "h3d_hub_deg_null_perperm.csv", index=False)

    pd.set_option("display.width", 220, "display.max_rows", 200)
    # A
    w = a.pivot(index=["study"], columns="model", values="mean_tau_star")[list(MODELS)]
    info = a.drop_duplicates("study").set_index("study")
    w.insert(0, "n_cond", info.n_conditions)
    w.insert(0, "group", info.group)
    w.insert(0, "trait", info.abbrev)
    print("\n== A: regulator τ*, mean over conditions fitted in all three variants")
    print(w.sort_values(["group", "baseline"], ascending=[False, False]).round(4)
          .to_string(index=False))
    print("\nMedians per model:")
    for g in ["IMD", "control"]:
        x = w[w.group == g]
        print(f"  {g:8s} (n={len(x)}): " + ", ".join(f"{m} {x[m].median():.4f}" for m in MODELS))
    for g in ["IMD", "control"]:
        x = w[w.group == g]
        for m in ["single", "nested"]:
            dec = int((x[m] < x.baseline).sum())
            p = wilcoxon(x.baseline, x[m], alternative="greater").pvalue
            print(f"  {g:8s} baseline → {m:6s}: decreased {dec}/{len(x)}; "
                  f"one-sided Wilcoxon (baseline > {m}) p = {p:.2g}")
    imd_nested = w[w.group == "IMD"].nested.median()
    print(f"  IMD median under the nested model {imd_nested:.4f}: "
          + ", ".join(f"{'above' if imd_nested > t else 'below'} {t:.2f}" for t in THRESHOLDS))
    # B
    print("\n== B: hub-annotation τ* (single-hub model), mean over fitted conditions")
    print(b.sort_values(["group", "mean_tau_star"], ascending=[False, False])
          [["abbrev", "group", "n_conditions", "mean_tau_star", "mean_tau_star_se"]]
          .round(4).to_string(index=False))
    for g in ["IMD", "control"]:
        print(f"  median {g}: {b[b.group == g].mean_tau_star.median():.4f} "
              f"(n={int((b.group == g).sum())})")
    # C
    print("\n== C: median DEGs of top-5 % hubs inside / outside the deg0 regulator set")
    print(c[["abbrev", "group", "condition", "n_regulators", "n_hubs_in", "n_hubs_out",
             "median_degs_in", "median_degs_out", "ratio"]].round(3).to_string(index=False))
    for g in ["IMD", "control"]:
        x = c[c.group == g].ratio.dropna()
        print(f"  {g}: median ratio {x.median():.3f}, ratio > 1 in {(x > 1).sum()}/{len(x)} cells")
    nan = c[c.ratio.isna()]
    if len(nan):
        print("  no ratio (no hubs in the set): " + ", ".join(
            f"{r.abbrev} {r.condition}" for r in nan.itertuples()))
    # D
    print("\n== D: median DEGs of hubs in the regulator set, real vs 200 pseudo-anchor sets")
    print(d[["abbrev", "condition", "real", "null_median", "null_q025", "null_q975",
             "percentile", "empirical_p", "n_null", "n_null_no_hubs"]]
          .round(4).to_string(index=False))

    rng = np.random.default_rng(1)
    with print_style():
        W, H = PRINT_W, 6.45
        fig = plt.figure(figsize=(W, H))
        top = H - 0.45
        panel_label(fig, 0.02, H - 0.05, "A", "Regulator τ* by model")
        ax = axes_in(fig, 0.62, top - 2.55, 2.75, 2.55)
        draw_a(ax, a)
        fig.legend(handles=[Line2D([], [], color=IMD, lw=0.6, marker="o", ms=2, label="IMD"),
                            Line2D([], [], color=CTRL, lw=0.6, marker="o", ms=2, label="Control"),
                            Line2D([], [], color="#52514e", lw=2.0, label="Group median"),
                            Line2D([], [], color=IMD, lw=0.6, alpha=0.3,
                                   label="IMD-median thresholds (0.10, 0.15)")],
                   loc="upper left", ncol=4, bbox_to_anchor=(0.45 / W, (H - 0.2) / H),
                   columnspacing=0.9, handlelength=1.3)

        panel_label(fig, 4.15, H - 0.05, "B", "Hub-annotation τ*")
        ax = axes_in(fig, 4.75, top - 2.55, 1.4, 2.55)
        strip(ax, b, "mean_tau_star", rng)
        ax.axhline(0, color="#9a9994", lw=0.5, zorder=0)
        ax.set_ylabel("τ*, mean over conditions\n(single-hub model)")
        ax.text(0.03, 0.02, "Same gene set\n(top 5 % hubs)\nfor every trait",
                transform=ax.transAxes, ha="left", va="bottom", fontsize=PT["tick"] - 1,
                color="#52514e")

        btop = top - 2.55 - 0.75
        panel_label(fig, 0.02, btop, "C", "Hubs inside vs outside regulator sets")
        ax = axes_in(fig, 0.62, btop - 0.35 - 1.75, 1.45, 1.75)
        strip(ax, c, "ratio", rng)
        ax.set_yscale("log")
        from common import plain_log_axis
        plain_log_axis(ax, "y")
        ax.axhline(1, color="#9a9994", lw=0.6, zorder=0)
        ax.set_ylim(0.9, 8)
        ax.set_ylabel("Median DEGs, hubs in set /\nhubs not in set (top 5 %)")
        ax.text(0.5, 0.98, "trait × condition", transform=ax.transAxes, ha="center",
                va="top", fontsize=PT["tick"] - 1, color="#52514e")

        panel_label(fig, 2.6, btop, "D", "Hub DEG counts vs matched null")
        ax = axes_in(fig, 3.75, btop - 0.35 - 1.3, 2.4, 1.3)
        draw_d(ax, d, diseases)
        fig.legend(handles=[Line2D([], [], color="#d0d0d0", lw=3.2, label="Null 2.5–97.5%"),
                            Line2D([], [], color="#6e6e6e", lw=0.9, marker="|", ms=6, ls="",
                                   label="Null median"),
                            Line2D([], [], color=REG_BLUE, marker="o", ms=4, ls="",
                                   label="Real, p < 0.05"),
                            Line2D([], [], color=REG_BLUE, marker="o", ms=4, mfc="white", ls="",
                                   label="Real, p ≥ 0.05")],
                   loc="upper left", ncol=2, bbox_to_anchor=(2.85 / W, (btop - 2.15) / H),
                   columnspacing=0.9, handlelength=1.4)
        save(fig, "fig_h3_hub_annotation_full", OUT, exact=True)
    single_panel(a, common_cells, status, diseases)


def single_panel(a, common_cells, status, diseases):
    """Supplementary single-column version: panel A only, no thresholds."""
    w = a.pivot(index="study", columns="model", values="mean_tau_star")[list(MODELS)]
    info = a.drop_duplicates("study").set_index("study")
    n = info.group.value_counts()
    print("\n== fig_h3_hub_annotation (single panel): plotted values")
    t = w.copy()
    t.insert(0, "conditions", info.conditions)
    t.insert(0, "group", info.group)
    t.insert(0, "trait", info.abbrev)
    print(t.sort_values(["group", "nested"], ascending=[False, False]).round(4)
          .to_string(index=False))
    print("Group medians (thick lines):")
    for g in ["IMD", "control"]:
        x = w[info.loc[w.index, "group"] == g]
        print(f"  {g:8s} (n={len(x)}): " + ", ".join(f"{m} {x[m].median():.4f}" for m in MODELS))
    excl = status[~common_cells & (status == "fitted").any(axis=1)]
    print("Cells excluded (fitted in some models, not all): " + "; ".join(
        f"{diseases.loc[s_, 'abbrev']} {c} ({', '.join(f'{m}: {r[m]}' for m in MODELS)})"
        for (s_, c), r in excl.iterrows()))
    never = sorted({diseases.loc[s_, "abbrev"] for s_, _ in
                    status[~(status == "fitted").any(axis=1)].index})
    print("Traits with no cell fitted in any model (not plotted): " + ", ".join(never))

    with print_style():
        W, H = 3.5, 3.5
        fig = plt.figure(figsize=(W, H))
        ax = axes_in(fig, 0.6, 0.62, 2.15, 2.5)
        draw_a(ax, a, thresholds=False, label_fs=PT["tick"] - 0.5, gap=0.045)
        fig.legend(handles=[Line2D([], [], color=IMD, lw=0.6, marker="o", ms=2,
                                   label=f"IMD (n = {n.get('IMD', 0)})"),
                            Line2D([], [], color=CTRL, lw=0.6, marker="o", ms=2,
                                   label=f"Control (n = {n.get('control', 0)})"),
                            Line2D([], [], color="#52514e", lw=2.0, label="Group median")],
                   loc="upper left", ncol=3, bbox_to_anchor=(0.02, 0.995),
                   columnspacing=1.1, handlelength=1.1, handletextpad=0.35)
        save(fig, "fig_h3_hub_annotation", OUT, exact=True)


if __name__ == "__main__":
    main()
