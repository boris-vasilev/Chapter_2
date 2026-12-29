"""Anchor (H4 gene) overlap with regulator and target sets, main deg0 design.

Steps (see anchor_overlap.md):
 1. gene-level overlap of anchors with regulator / target sets
 2. bp share of set windows (gene body +/- 10 kb, chr 1-22) inside anchor windows
    (proxy for the SNP share; no .annot.gz or 1000G .bim files are stored locally)
 3. crude additive contribution of anchor windows to the set enrichment
 5. any-coloc-gene content of real vs matched pseudo-anchor sets (AITD, ASTCO)

Run from the repo root:  python analyses/anchor_overlap/anchor_overlap.py
Reads only; writes into analyses/anchor_overlap/.
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DESIGN = "deg0_cells50_ot1_p0.05_z2.0_lfc0.5_h40.8_k1-1_w10000_snp1000"
GS = ROOT / "results/ldsc" / DESIGN / "gene_sets"
HER = ROOT / "build" / DESIGN / "heritability/heritability_long.csv"
PERM = ROOT / "results/ldsc_permutation" / f"{DESIGN}_bins4-5_knn20_seed42"
OUT = Path(__file__).resolve().parent
WINDOW = 10_000
CONDS = ["Rest", "Stim8hr", "Stim48hr"]
SETS = {"regulators_H4": "regulators", "targets_H4": "targets"}
AUTOSOMES = {str(i) for i in range(1, 23)}


def read_set(p):
    if not p.exists():
        return None
    return {l.strip() for l in p.read_text().splitlines() if l.strip()}


def load_coords(path):
    c = pd.read_csv(path, sep=r"\s+", dtype={"CHR": str})
    c = c[c.CHR.isin(AUTOSOMES)]  # make_annot is run on chr 1-22 only
    return {g: (ch, s, e) for g, ch, s, e in c[["GENE", "CHR", "START", "END"]].itertuples(index=False)}


def windows(genes, coords):
    """Union of gene body +/- WINDOW intervals per chromosome (as in LDSC make_annot)."""
    by = {}
    for g in genes:
        if g in coords:
            ch, s, e = coords[g]
            by.setdefault(ch, []).append((max(0, s - WINDOW), e + WINDOW))
    merged = {}
    for ch, iv in by.items():
        iv.sort()
        out = [list(iv[0])]
        for s, e in iv[1:]:
            if s <= out[-1][1]:
                out[-1][1] = max(out[-1][1], e)
            else:
                out.append([s, e])
        merged[ch] = out
    return merged


def length(w):
    return sum(e - s for iv in w.values() for s, e in iv)


def intersect_len(a, b):
    tot = 0
    for ch in set(a) & set(b):
        x, y, i, j = a[ch], b[ch], 0, 0
        while i < len(x) and j < len(y):
            lo, hi = max(x[i][0], y[j][0]), min(x[i][1], y[j][1])
            if hi > lo:
                tot += hi - lo
            if x[i][1] < y[j][1]:
                i += 1
            else:
                j += 1
    return tot


def genes_with_window_overlap(genes, coords, wref):
    """Number of genes whose own +/-10 kb window overlaps any interval in wref."""
    n = 0
    for g in genes:
        if g not in coords:
            continue
        ch, s, e = coords[g]
        lo, hi = max(0, s - WINDOW), e + WINDOW
        if any(min(hi, b) > max(lo, a) for a, b in wref.get(ch, [])):
            n += 1
    return n


# ---------------------------------------------------------------- inputs
info = pd.read_csv(ROOT / "data/GWAS_study_info.csv")
build = dict(zip(info.study, info.build))
dis = pd.read_csv(ROOT / "vis/diseases.csv")
group = dict(zip(dis.study, dis.group))
abbrev = dict(zip(dis.study, dis.abbrev))
coords = {"GRCh37": load_coords(ROOT / "data/gene_coord.txt"),
          "GRCh38": load_coords(ROOT / "data/gene_coord_hg38.txt")}
her = pd.read_csv(HER)
her_idx = her.set_index(["study", "condition", "annot"])

# ---------------------------------------------------------------- steps 1-3
rows = []
for study in sorted(build):
    co = coords[build[study]]
    for cond in CONDS:
        anchors = read_set(GS / f"{study}_{cond}_H4_genes.txt")
        if anchors is None:
            continue
        aw = windows(anchors, co)
        try:
            ha = her_idx.loc[(study, cond, "H4_genes")]
        except KeyError:
            ha = None
        anchor_fitted = ha is not None and ha.status == "fitted"
        E_a = ha.enrichment if anchor_fitted else np.nan
        for annot, label in SETS.items():
            S = read_set(GS / f"{study}_{cond}_{annot}.txt")
            S = S if S is not None else set()
            sw = windows(S, co)
            bp_set, bp_ov = length(sw), intersect_len(sw, aw)
            s = bp_ov / bp_set if bp_set else np.nan
            try:
                hs = her_idx.loc[(study, cond, annot)]
            except KeyError:
                hs = None
            st = hs.status if hs is not None else "not in table"
            fitted = st == "fitted"
            E_s = hs.enrichment if fitted else np.nan
            SE_s = hs.enrichment_se if fitted else np.nan
            ok = fitted and anchor_fitted and s < 1
            contrib = s * E_a + (1 - s) if ok else np.nan
            E_na = (E_s - s * E_a) / (1 - s) if ok else np.nan
            n_in = len(S & anchors)
            rows.append(dict(
                study=study, trait=abbrev.get(study, study), group=group.get(study), build=build[study],
                condition=cond, set=label,
                n_anchors=len(anchors), n_set=len(S),
                n_anchors_in_set=n_in,
                frac_set_genes_anchor=n_in / len(S) if S else np.nan,
                frac_anchors_in_set=n_in / len(anchors) if anchors else np.nan,
                n_set_genes_window_overlaps_anchor_window=genes_with_window_overlap(S, co, aw),
                n_set_genes_no_coord=len([g for g in S if g not in co]),
                bp_set_windows=bp_set, bp_anchor_windows=length(aw), bp_set_in_anchor_windows=bp_ov,
                s_bp_share=s,
                set_status=st, anchor_status=ha.status if ha is not None else "not in table",
                set_prop_snps=hs.prop_snps if fitted else np.nan,
                E_anchor=E_a, E_set=E_s, E_set_se=SE_s,
                E_set_sig=bool(hs.enrichment_sig) if fitted else np.nan,
                tau_star_sig=bool(hs.tau_star_sig) if fitted else np.nan,
                contrib_anchor_only=contrib,
                contrib_over_E_set=contrib / E_s if ok else np.nan,
                frac_excess_from_anchor=s * (E_a - 1) / (E_s - 1) if ok and E_s > 1 else np.nan,
                E_nonanchor_implied=E_na,
                z_nonanchor_heuristic=(E_na - 1) / SE_s if ok else np.nan,
            ))
df = pd.DataFrame(rows)
# the anchor-count columns are duplicated for the two set rows; the counts columns
# for "frac_set_genes_window_overlap" are added here for convenience
df["frac_set_genes_window_overlaps_anchor_window"] = df.n_set_genes_window_overlaps_anchor_window / df.n_set.replace(0, np.nan)
df.to_csv(OUT / "anchor_overlap.csv", index=False)

# ---------------------------------------------------------------- bp proxy check
fit = df[df.set_status == "fitted"].copy()
bp_check = []
for (b,), g in fit.groupby(["build"]):
    r = np.corrcoef(g.bp_set_windows, g.set_prop_snps)[0, 1]
    rs = g[["bp_set_windows", "set_prop_snps"]].rank().corr().iloc[0, 1]
    bp_check.append(dict(build=b, n=len(g), pearson=r, spearman=rs,
                         prop_snps_per_Mb_median=(g.set_prop_snps / (g.bp_set_windows / 1e6)).median(),
                         prop_snps_per_Mb_min=(g.set_prop_snps / (g.bp_set_windows / 1e6)).min(),
                         prop_snps_per_Mb_max=(g.set_prop_snps / (g.bp_set_windows / 1e6)).max()))
pd.DataFrame(bp_check).to_csv(OUT / "bp_proxy_check.csv", index=False)

# ---------------------------------------------------------------- step 5
coloc = pd.read_csv(ROOT / "data/coloc_dat.tsv", sep="\t", usecols=["imd", "cell_type", "H4", "Gene_id"])
coloc = coloc[(coloc.cell_type == "CD4") & (coloc.H4 > 0.8)]
any_coloc = set(coloc.Gene_id.str.replace(r"\..*", "", regex=True))

perm_rows = []
for study, cond in [("AITD_Saevarsdottir_32581359_1", c) for c in CONDS] + \
                   [("ASTCO_Ferreira_30929738_1", c) for c in ["Rest", "Stim48hr"]]:
    co = coords[build[study]]
    cw = windows(any_coloc, co)
    own = read_set(GS / f"{study}_{cond}_H4_genes.txt")
    ow = windows(own, co)
    for annot, label in SETS.items():
        def stats(S, which):
            sw = windows(S, co)
            L = length(sw)
            return dict(which=which, n=len(S),
                        frac_any_coloc=len(S & any_coloc) / len(S) if S else np.nan,
                        frac_own_anchor=len(S & own) / len(S) if S else np.nan,
                        s_bp_any_coloc=intersect_len(sw, cw) / L if L else np.nan,
                        s_bp_own_anchor=intersect_len(sw, ow) / L if L else np.nan)
        real = stats(read_set(GS / f"{study}_{cond}_{annot}.txt"), "real")
        nulls = []
        for pdir in sorted((PERM / study).glob("perm*")):
            if not pdir.name[4:].isdigit():  # skip permreal (= the real sets)
                continue
            S = read_set(pdir / "gene_sets" / f"{study}_{cond}_{annot}.txt")
            if S is None:
                continue
            nulls.append(stats(S, pdir.name))
        nd = pd.DataFrame(nulls)
        out = dict(study=study, trait=abbrev[study], condition=cond, set=label, n_perm=len(nd),
                   real_n=real["n"], null_n_median=nd.n.median())
        for k in ["frac_any_coloc", "s_bp_any_coloc", "s_bp_own_anchor"]:
            out[f"real_{k}"] = real[k]
            out[f"null_{k}_median"] = nd[k].median()
            out[f"null_{k}_q025"] = nd[k].quantile(0.025)
            out[f"null_{k}_q975"] = nd[k].quantile(0.975)
            out[f"p_null_ge_real_{k}"] = (1 + (nd[k] >= real[k]).sum()) / (len(nd) + 1)
        out["real_frac_own_anchor"] = real["frac_own_anchor"]
        out["null_frac_own_anchor_median"] = nd.frac_own_anchor.median()
        perm_rows.append(out)
pd.DataFrame(perm_rows).to_csv(OUT / "anchor_overlap_matched_null.csv", index=False)
print("n any-coloc genes:", len(any_coloc))
print("done")
