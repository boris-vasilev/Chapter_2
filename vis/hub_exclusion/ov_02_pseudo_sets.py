#!/usr/bin/env python
"""Pseudo-anchor gene sets for all 18 traits x 3 conditions, deg0, perms
1..200, seed 42, by calling nf_ldsc_permutation/bin/make_permutation_gene_sets.py
directly (one subprocess per study x condition x perm, as the Nextflow
PERM_GENE_SETS process does; no Nextflow). Settings are the permutation
pipeline's defaults (nf_ldsc_permutation/nextflow.config): 4 degree bins,
5 expression bins, k-NN 20, H4 > 0.8, |logFC| >= 0.5, k 1-1, CD4.

Gene-coordinate files by GWAS build (data/GWAS_study_info.csv), as refs.nf:
GRCh37 -> gene_coord.txt / gene_coord_protein_coding.txt,
GRCh38 -> gene_coord_hg38.txt / gene_coord_protein_coding_hg38.txt.

Output: results/pseudo_anchor_sets/<deg0>/<study>/perm<P>/gene_sets/ (the
permutation pipeline's layout). Existing complete outputs are skipped.
Checks: every input exists (lists missing ones and stops); AITD and COA
perms 1-5 equal results/ldsc_permutation/<deg0>_bins4-5_knn20_seed42/ as
sets for every condition there. Writes data/ov_pseudo_generation.csv.

  uv run ov_02_pseudo_sets.py [--jobs 8]
"""

import argparse
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

from ov_common import (CONDS, DATA, DEG0_DIR, DOUT, PERM_REF, PSEUDO_DIR, ROOT,
                       studies)

SCRIPT = ROOT / "nf_ldsc_permutation" / "bin" / "make_permutation_gene_sets.py"
N_PERM = 200
ANNOTS = ["regulators_H4", "targets_H4", "H4_genes"]
COORD = {"GRCh37": ("gene_coord.txt", "gene_coord_protein_coding.txt"),
         "GRCh38": ("gene_coord_hg38.txt", "gene_coord_protein_coding_hg38.txt")}
CHECK_STUDIES = ["AITD_Saevarsdottir_32581359_1", "ASTCO_Ferreira_30929738_1"]


def inputs():
    need = {"DE_results.csv (deg0)": DEG0_DIR / "DE_results.csv",
            "coloc_dat.tsv": DATA / "coloc_dat.tsv",
            "screen_expression.tsv": DATA / "screen_expression.tsv",
            "GWAS_study_info.csv": DATA / "GWAS_study_info.csv",
            "make_permutation_gene_sets.py": SCRIPT}
    for b, (gc, pc) in COORD.items():
        need[gc] = DATA / gc
        need[pc] = DATA / pc
    missing = [f"{k}: {p}" for k, p in need.items() if not p.exists()]
    if missing:
        sys.exit("Missing inputs:\n  " + "\n  ".join(missing))
    print("All inputs present:\n  " + "\n  ".join(str(p) for p in need.values()))


def out_dir(study, perm):
    return PSEUDO_DIR / study / f"perm{perm}" / "gene_sets"


def done(study, cond, perm):
    d = out_dir(study, perm)
    return (all((d / f"{study}_{cond}_{a}.txt").exists() for a in ANNOTS)
            and (d / f"{study}_{cond}_matching.tsv").exists())


def command(study, cond, perm, build):
    gc, pc = COORD[build]
    return [sys.executable, str(SCRIPT),
            "--de-results", str(DEG0_DIR / "DE_results.csv"),
            "--coloc", str(DATA / "coloc_dat.tsv"),
            "--expression", str(DATA / "screen_expression.tsv"),
            "--gene-coord", str(DATA / gc), "--protein-coding-coord", str(DATA / pc),
            "--study", study, "--condition", cond,
            "--cell-type", "CD4", "--h4-threshold", "0.8",
            "--min-anchors-per-regulator", "1", "--min-perturbations-per-target", "1",
            "--min-abs-logfc", "0.5", "--n-degree-bins", "4", "--n-expr-bins", "5",
            "--knn-k", "20", "--base-seed", "42", "--perm", str(perm),
            "--out-dir", str(out_dir(study, perm))]


def run(job):
    r = subprocess.run(job, capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(f"{' '.join(job[-10:])}\n{r.stderr[-2000:]}")


def read_set(p):
    return {x.strip() for x in open(p) if x.strip()} if p.exists() else None


def check_reference():
    rows = []
    for s in CHECK_STUDIES:
        for c in CONDS:
            if not (PERM_REF / s / "perm1" / "gene_sets" / f"{s}_{c}_H4_genes.txt").exists():
                continue                                   # condition not in the reference runs
            for p in range(1, 6):
                for a in ANNOTS:
                    f = f"{s}_{c}_{a}.txt"
                    ref = read_set(PERM_REF / s / f"perm{p}" / "gene_sets" / f)
                    new = read_set(out_dir(s, p) / f)
                    rows.append({"study": s, "condition": c, "perm": p, "annot": a,
                                 "n_ref": len(ref), "n_new": len(new), "identical": ref == new})
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=8)
    args = ap.parse_args()
    inputs()
    build = pd.read_csv(DATA / "GWAS_study_info.csv").set_index("study")["build"]
    todo = [command(s, c, p, build[s]) for s in studies() for c in CONDS
            for p in range(1, N_PERM + 1) if not done(s, c, p)]
    total = len(studies()) * len(CONDS) * N_PERM
    print(f"{total} study x condition x perm runs; {len(todo)} to run with {args.jobs} jobs")
    t0 = time.time()
    with ThreadPoolExecutor(args.jobs) as ex:
        for i, _ in enumerate(ex.map(run, todo), 1):
            if i % 500 == 0:
                print(f"  {i}/{len(todo)}  {time.time() - t0:.0f} s", flush=True)
    elapsed = time.time() - t0
    print(f"Generation: {len(todo)} runs in {elapsed:.0f} s ({elapsed / 60:.1f} min)")

    chk = check_reference()
    chk.to_csv(DOUT / "ov_pseudo_reference_check.csv", index=False)
    pd.DataFrame([{"runs": len(todo), "jobs": args.jobs, "seconds": round(elapsed, 1)}]
                 ).to_csv(DOUT / "ov_pseudo_generation.csv", index=False)
    g = chk.groupby(["study", "condition"]).identical.agg(["sum", "size"])
    print("Reference check (perms 1-5, regulators / targets / H4_genes, as sets):")
    print(g.to_string())
    if not chk.identical.all():
        sys.exit("Pseudo-anchor reference check FAILED")
    print("Reference check PASS")


if __name__ == "__main__":
    main()
