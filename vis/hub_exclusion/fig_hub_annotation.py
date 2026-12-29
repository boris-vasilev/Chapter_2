#!/usr/bin/env python
"""hub_annotation - does adding a hub annotation to the S-LDSC fit change
regulator-set tau*?

Three joint per-condition fits (baselineLD + anchors + regulators + targets):
  baseline       results/ldsc/<deg0>
  single hub     <deg0>_hubannot0.95            + one annotation: top 5 % hubs
  nested hubs    <deg0>_hubannot0.95-0.975-0.99 + top 5 / 2.5 / 1 % hubs
each read with heritability/01_collect_results.tidy().

Per-trait regulator tau*, mean over the conditions fitted in all three
models; one line per trait across the models, thick lines = median over
IMDs / controls.

Writes supp/hub_exclusion/hub_annotation.pdf, data/hub_exclusion/
h3a_tau_star_by_model.csv (plotted values, with the mean SE of tau*) and
h3_regulator_status.csv (fit status per trait x condition x model).
"""

import importlib

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from ov_common import DEG0, DOUT, SUPP_HX, ldsc_dir, load_diseases  # sets sys.path
from common import GROUP_COLORS, PT, axes_in, print_style, save

collect_results = importlib.import_module("01_collect_results")

MODELS = {"baseline": DEG0, "single": DEG0 + "_hubannot0.95",
          "nested": DEG0 + "_hubannot0.95-0.975-0.99"}
MODEL_LABEL = {"baseline": "Baseline", "single": "+ hubs\n(top 5 %)",
               "nested": "+ nested hubs\n(5 / 2.5 / 1 %)"}
CTRL = "#b5b4af"
IMD = GROUP_COLORS["IMD"]


def grp(diseases, s):
    return "IMD" if diseases.loc[s, "group"] == "IMD" else "control"


# ---- data -------------------------------------------------------------------

def long_tables(diseases):
    return {m: collect_results.tidy(ldsc_dir(v), diseases)[0] for m, v in MODELS.items()}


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
                         "mean_tau_star": g.tau_star.mean(),
                         "mean_tau_star_se": g.tau_star_se.mean()})
    return pd.DataFrame(rows)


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


def draw_a(ax, a, label_fs=PT["tick"] - 0.5, gap=0.045):
    xs = range(len(MODELS))
    w = a.pivot(index="study", columns="model", values="mean_tau_star")[list(MODELS)]
    g = a.drop_duplicates("study").set_index("study")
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


# ---- main -------------------------------------------------------------------

def main():
    diseases = load_diseases()
    L = long_tables(diseases)
    status, common_cells = flag_missing(L, diseases)
    a = panel_a_table(L, common_cells, diseases)
    status.reset_index().to_csv(DOUT / "h3_regulator_status.csv", index=False)
    a.to_csv(DOUT / "h3a_tau_star_by_model.csv", index=False)
    single_panel(a, common_cells, status, diseases)


def single_panel(a, common_cells, status, diseases):
    """Single-column supplementary figure."""
    w = a.pivot(index="study", columns="model", values="mean_tau_star")[list(MODELS)]
    info = a.drop_duplicates("study").set_index("study")
    n = info.group.value_counts()
    print("\n== fig_hub_annotation (single panel): plotted values")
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
        draw_a(ax, a)
        fig.legend(handles=[Line2D([], [], color=IMD, lw=0.6, marker="o", ms=2,
                                   label=f"IMD (n = {n.get('IMD', 0)})"),
                            Line2D([], [], color=CTRL, lw=0.6, marker="o", ms=2,
                                   label=f"Control (n = {n.get('control', 0)})"),
                            Line2D([], [], color="#52514e", lw=2.0, label="Group median")],
                   loc="upper left", ncol=3, bbox_to_anchor=(0.02, 0.995),
                   columnspacing=1.1, handlelength=1.1, handletextpad=0.35)
        save(fig, SUPP_HX / "hub_annotation", exact=True)


if __name__ == "__main__":
    main()
