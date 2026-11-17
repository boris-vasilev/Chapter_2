"""Panel D - how many of a trait's upstream regulators random matched anchors also reach.

Recovery = |pseudo-anchor regulators ∩ real regulators| / |real regulators|,
for 200 property-matched pseudo-anchor sets per trait x condition, all
knockdowns kept (pct_removed == 0). Point = median over the 200 draws,
bar = 2.5-97.5% of draws.

Input: figures/hub_exclusion/data/ov_2_trait.csv and ov_2_group.csv, written
by vis/hub_exclusion/ov_03_recovery.py from the pseudo-anchor gene sets
(results/pseudo_anchor_sets/<deg0>/) and the deg0 edge table. Its checks
(ov_2_checks.csv) must all pass: pseudo regulator files equal the
re-expansion, and AITD / COA at rest equal the chapter's Fig. 5C draw by draw.
"""

import pandas as pd

import poster_style as ps

DODGE = {"Rest": -0.25, "Stim8hr": 0.0, "Stim48hr": 0.25}


def main():
    num = ps.Numbers("D")
    d = ps.diseases()
    checks = pd.read_csv(ps.HX / "ov_2_checks.csv")
    assert checks["pass"].all(), checks[~checks["pass"]]
    t = pd.read_csv(ps.HX / "ov_2_trait.csv").query("pct_removed == 0").copy()
    grp = pd.read_csv(ps.HX / "ov_2_group.csv").query("pct_removed == 0")
    t["group"] = t.study.map(d.group)
    src_t, src_g = ps.rel(ps.HX / "ov_2_trait.csv"), ps.rel(ps.HX / "ov_2_group.csv")

    num.add("traits x conditions plotted", len(t), src_t, "pct_removed == 0", "rows")
    num.add("traits per class", "; ".join(f"{g}: {n}" for g, n in t.groupby("group").study.nunique().items()),
            src_t, "study, group", "unique traits")
    num.add("draws per trait x condition", 200, "vis/hub_exclusion/ov_03_recovery.py",
            "N_PERM", "constant in the generating script (pseudo-anchor perm1..perm200)")
    num.add("real regulator set size, range", f"{t.n_real.min()}-{t.n_real.max()}", src_t, "n_real", "min-max")
    imd = grp[grp.group == "IMD"].set_index("condition").hub
    ctl = grp[grp.group == "control"].set_index("condition").hub
    imd_txt = num.add("IMD median recovery by condition (Rest / 8 h / 48 h)",
                      " / ".join(ps.fmt_pct(imd[c]) for c in ps.CONDS), src_g,
                      "hub (group == IMD, pct_removed == 0)", "median over traits of per-trait median")
    ctl_txt = num.add("control median recovery by condition (Rest / 8 h / 48 h)",
                      " / ".join(ps.fmt_pct(ctl[c]) for c in ps.CONDS), src_g,
                      "hub (group == control, pct_removed == 0)", "median over traits of per-trait median")
    imd_range = num.add("IMD median recovery, range over conditions",
                        f"{ps.fmt_pct(imd.min())}–{ps.fmt_pct(imd.max())}", src_g, "hub", "min-max")
    top = t.loc[t.hub_median.idxmax()]
    num.add("highest per-trait median", f"{d.abbrev[top.study]} {ps.COND_LABEL[top.condition]}: "
            f"{ps.fmt_pct(top.hub_median)} (95% of draws {ps.fmt_pct(top.hub_q025)}–{ps.fmt_pct(top.hub_q975)})",
            src_t, "hub_median, hub_q025, hub_q975", "max over trait x condition")
    for ab in ["AITD", "COA"]:
        r = t[(t.study.map(d.abbrev) == ab) & (t.condition == "Rest")].iloc[0]
        num.add(f"{ab} at rest (matches chapter Fig. 5C)", ps.fmt_pct(r.hub_median, 1), src_t,
                "hub_median", "median over 200 draws")

    # ------------------------------------------------------------ figure
    order = ps.trait_order(d)
    x = {s: i for i, s in enumerate(order)}
    fig = ps.figure("D")
    ax = fig.add_axes([0.10, 0.31, 0.88, 0.46])
    for r in t.itertuples():
        xx, col = x[r.study] + DODGE[r.condition], ps.GROUP_COLOR[r.group]
        ax.plot([xx, xx], [100 * r.hub_q025, 100 * r.hub_q975], color=col, lw=2)
        ax.plot(xx, 100 * r.hub_median, marker=ps.COND_MARKER[r.condition], ms=9, color=col, ls="")
    n_imd = (d.loc[order, "group"] == "IMD").sum()
    ax.axvline(n_imd - 0.5, color=ps.TEXT, lw=1)
    ax.set_xlim(-0.6, len(order) - 0.4)
    ax.set_ylim(0, 100)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.grid(axis="y", color="#EEEEEE", lw=1)
    ax.set_axisbelow(True)
    ax.set_xticks(range(len(order)), [d.abbrev[s] for s in order], rotation=90)
    for lab, s in zip(ax.get_xticklabels(), order):
        lab.set_color(ps.GROUP_COLOR[d.group[s]])
    ax.tick_params(axis="x", length=0)
    fig.text(0.02, 0.80, "Regulators also reached from random matched anchors (%)", ha="left")

    from matplotlib.lines import Line2D
    handles = [Line2D([], [], marker=ps.COND_MARKER[c], ls="", color=ps.TEXT, ms=9, label=ps.COND_LABEL[c])
               for c in ps.CONDS]
    handles.append(Line2D([], [], color=ps.TEXT, lw=2, label="95% of 200 draws"))
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.0, 1.0), ncol=4,
               handletextpad=0.3, columnspacing=1.2)
    ps.save(fig, "panel_D", t.assign(abbrev=t.study.map(d.abbrev))[
        ["abbrev", "group", "condition", "n_real", "hub_median", "hub_q025", "hub_q975"]])

    hl = pd.read_csv(ps.HL).query("annot == 'regulators_H4' and status == 'fitted'")   # traits shown in panel B
    extra = "; ".join(f"{d.abbrev[s]}, {d.display_name[s]}" for s in order if s not in set(hl.study))
    caption = (
        f"Random property-matched anchors recover about 40% of the same upstream regulators "
        f"(median over immune-mediated traits {imd_range}; non-IMD controls {ctl_txt}, Rest / 8 h / 48 h). "
        f"Each point is the median over 200 sets of random anchors matched gene by gene on baseline expression "
        f"and number of regulators and targets, expanded with the same rules; bars, 2.5–97.5% of draws. "
        f"n = {(t.group == 'IMD').sum() // 3} immune-mediated (blue) and {(t.group == 'control').sum() // 3} "
        f"non-IMD control traits (orange) × 3 conditions. Abbreviations as in panel B; {extra}.")
    return num.rows, caption


if __name__ == "__main__":
    main()
