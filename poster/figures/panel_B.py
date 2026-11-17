"""Panel B - heritability enrichment vs tau* for every regulator set.

One row per trait (traits with at least one fitted regulator set); enrichment
and tau* side by side; one point per culture condition (marker shape) with its
95% CI (estimate +/- 1.96 SE, block-jackknife SE from S-LDSC, unadjusted).
Filled = BH FDR < 0.05 (chapter rule: BH within regulator + target sets,
enrichment two-sided, tau* one-sided). Target sets: chapter only.

Input: HL = figures/deg0/data/heritability/heritability_long.csv, built by
vis/heritability/01_collect_results.py from results/ldsc/<deg0>/ldsc_results.
tau* = tau * sd(annotation) * M / h2g is computed there; this script only
reads it. Enrichment is checked against the raw .results files.
"""

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

import poster_style as ps

ANNOT = "regulators_H4"
STATS = [("enrichment", "Heritability enrichment", 1.0), ("tau_star", "τ*", 0.0)]
XLIM = {"enrichment": (0.2, 40), "tau_star": (-0.6, 0.9)}
DODGE = {"Rest": -0.25, "Stim8hr": 0.0, "Stim48hr": 0.25}


def check_raw(fit):
    """Enrichment in HL equals the raw ldsc .results value for every plotted set."""
    for r in fit.itertuples():
        res = pd.read_csv(ps.LDSC / "ldsc_results" / r.study / f"{r.condition}_combined.results", sep="\t")
        assert np.isclose(res.loc[res.Category == r.category, "Enrichment"].item(), r.enrichment)


def main():
    num = ps.Numbers("B")
    d = ps.diseases()
    h = pd.read_csv(ps.HL).query("annot == @ANNOT")
    h["group"], h["abbrev"] = h.study.map(d.group), h.study.map(d.abbrev)
    fit = h[h.status == "fitted"].copy()
    check_raw(fit)
    for s, _, _ in STATS:
        fit[f"{s}_lo"] = fit[s] - 1.96 * fit[f"{s}_se"]
        fit[f"{s}_hi"] = fit[s] + 1.96 * fit[f"{s}_se"]
    srel = ps.rel(ps.HL)

    n_possible = num.add("possible regulator sets (18 traits x 3 conditions)", len(h), srel,
                         "annot == regulators_H4", "count")
    n_fit = num.add("regulator sets with an estimate", len(fit), srel, "status == 'fitted'", "count")
    miss = h[h.status != "fitted"]
    num.add("sets without an estimate, by trait and reason", "; ".join(
        f"{d.abbrev[r.study]} {ps.COND_LABEL[r.condition]}: {r.status}" for r in miss.itertuples()),
        srel, "status", "rows not fitted")
    no_est = [s for s in ps.trait_order(d) if s not in set(fit.study)]
    num.add("traits with no regulator estimate (row omitted)", ", ".join(d.loc[no_est, "display_name"]), srel,
            "status", "no fitted condition")
    counts = {}
    for g in ["IMD", "control"]:
        f = fit[fit.group == g]
        counts[g] = dict(
            n=num.add(f"{g}: fitted regulator sets", len(f), srel, "group, status", "count"),
            traits=num.add(f"{g}: traits shown", f.study.nunique(), srel, "study", "unique"),
            enr=num.add(f"{g}: enrichment FDR < 0.05", int(f.enrichment_sig.sum()), srel,
                        "enrichment_sig", "BH within regulator+target sets, two-sided"),
            tau=num.add(f"{g}: tau* FDR < 0.05", int(f.tau_star_sig.sum()), srel,
                        "tau_star_sig", "BH within regulator+target sets, one-sided"),
            enr_ci=num.add(f"{g}: enrichment 95% CI excludes 1 (unadjusted)", int((f.enrichment_lo > 1).sum()),
                           srel, "enrichment, enrichment_se", "est - 1.96 SE > 1"),
            tau_ci=num.add(f"{g}: tau* 95% CI excludes 0 (unadjusted)", int((f.tau_star_lo > 0).sum()),
                           srel, "tau_star, tau_star_se", "est - 1.96 SE > 0"))
    num.add("regulator sets with tau* FDR < 0.05", "; ".join(
        f"{r.abbrev} {ps.COND_LABEL[r.condition]} (τ* {r.tau_star:.2f}, 95% CI {r.tau_star_lo:.2f} to "
        f"{r.tau_star_hi:.2f}, q = {r.tau_star_fdr:.3f})" for r in fit[fit.tau_star_sig].itertuples()),
        srel, "tau_star, tau_star_se, tau_star_fdr", "as above")
    num.add("IMD median enrichment | median tau*", f"{fit[fit.group == 'IMD'].enrichment.median():.2f} | "
            f"{fit[fit.group == 'IMD'].tau_star.median():.2f}", srel, "enrichment, tau_star", "median over sets")
    clipped = sum(((fit[f"{s}_lo"] < XLIM[s][0]) | (fit[f"{s}_hi"] > XLIM[s][1])).sum() for s, _, _ in STATS)
    num.add("CIs truncated at the axis limits", int(clipped), srel, "estimate +/- 1.96 SE", f"outside {XLIM}")
    assert (fit.enrichment.between(*XLIM["enrichment"]) & fit.tau_star.between(*XLIM["tau_star"])).all()

    # ------------------------------------------------------------ figure
    order = [s for s in ps.trait_order(d) if s in set(fit.study)]
    y = {s: i for i, s in enumerate(order)}
    fig = ps.figure("B")
    axes = fig.subplots(1, 2, sharey=True, gridspec_kw=dict(left=0.19, right=0.985, top=0.89,
                                                            bottom=0.12, wspace=0.12))
    for ax, (stat, lab, ref) in zip(axes, STATS):
        for r in fit.itertuples():
            yy, col = y[r.study] + DODGE[r.condition], ps.GROUP_COLOR[r.group]
            sig = r.enrichment_sig if stat == "enrichment" else r.tau_star_sig
            ax.plot([getattr(r, f"{stat}_lo"), getattr(r, f"{stat}_hi")], [yy, yy], color=col, lw=1.2, alpha=0.45)
            ax.plot(getattr(r, stat), yy, marker=ps.COND_MARKER[r.condition], ms=10, mew=2,
                    color=col, mfc=col if sig else "white", ls="")
        ax.axvline(ref, color=ps.NAVY, lw=1.5, ls="--", zorder=0)
        ax.set_xlim(*XLIM[stat])
        if stat == "enrichment":
            ax.set_xscale("log", base=2)
            ax.set_xticks([0.25, 1, 4, 16], ["¼", "1", "4", "16"])
            ax.minorticks_off()
        else:
            ax.set_xticks([-0.5, 0, 0.5])
        ax.set_xlabel(lab)
        ax.grid(axis="y", color="#EEEEEE", lw=1)
        ax.axhline(sum(d.group[s] == "IMD" for s in order) - 0.5, color=ps.TEXT, lw=1)
    axes[0].set_ylim(len(order) - 0.5, -0.5)
    axes[0].set_yticks(range(len(order)), [d.abbrev[s] for s in order])
    for t, s in zip(axes[0].get_yticklabels(), order):
        t.set_color(ps.GROUP_COLOR[d.group[s]])
    axes[0].tick_params(axis="y", length=0)

    handles = [Line2D([], [], marker=ps.COND_MARKER[c], ls="", color=ps.TEXT, mfc="white", ms=10, mew=2,
                      label=ps.COND_LABEL[c]) for c in ps.CONDS]
    handles.append(Line2D([], [], marker="o", ls="", color=ps.TEXT, ms=10, label="filled: FDR < 0.05"))
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.0, 1.0), ncol=4,
               handletextpad=0.2, columnspacing=1.0)
    ps.save(fig, "panel_B", fit[["abbrev", "group", "condition", "n_genes", "enrichment", "enrichment_lo",
                                 "enrichment_hi", "enrichment_fdr", "enrichment_sig", "tau_star", "tau_star_lo",
                                 "tau_star_hi", "tau_star_fdr", "tau_star_sig"]])

    ci, cc = counts["IMD"], counts["control"]
    abbr = "; ".join(f"{d.abbrev[s]}, {d.display_name[s]}" for s in order)
    caption = (
        f"Regulator sets of immune-mediated diseases are usually enriched for heritability ({ci['enr']} of "
        f"{ci['n']} sets; non-IMD controls {cc['enr']} of {cc['n']}), but only {ci['tau']} of {ci['n']} have a "
        f"τ* that survives correction. Bars, unadjusted 95% CIs (truncated at the axis); filled, "
        f"Benjamini–Hochberg FDR < 0.05 over regulator and target sets (enrichment two-sided, τ* one-sided). "
        f"Blue, {ci['traits']} immune-mediated traits; orange, {cc['traits']} of 6 non-IMD control traits with "
        f"an estimate ({', '.join(d.loc[no_est, 'display_name'])}: none); {n_fit} of {n_possible} trait × "
        f"condition sets fitted. {abbr}.")
    return num.rows, caption


if __name__ == "__main__":
    main()
