"""Step 2: ALDH16A1 and DERA in CPTAC tumors and adjacent normal tissue.

Per tumor cohort (3 RNA + 3 protein components as covariates): protein-protein partial correlation after both RNAs,
RNA-RNA partial correlation, the two cross directions (ALDH16A1 RNA with DERA protein given DERA RNA, and the
reverse), and unadjusted Spearman correlations. Transcriptome scans: every expressed RNA against DERA protein (given
DERA RNA) and against ALDH16A1 protein (given ALDH16A1 RNA), medians over the ten cohorts; and ALDH16A1 RNA against
every protein given that protein's RNA. Adjacent normal tissue: the same pair models without components. Copy
number: Spearman correlation of each gene's copy number with its RNA and with its protein (dosage attenuation).
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

import coabund as cb
from common import CLIENT, CONTROL, PARTNER, PREP, write_tsv

A, D, H = PARTNER, CLIENT, CONTROL


def pair_models(r, p, X):
    g = lambda df, k: df[k].values if k in df else np.full(len(df), np.nan)
    rows = {}
    rows["PP_both_RNAs"] = cb.pcor(g(p, D), g(p, A), [g(r, D), g(r, A)], X)
    rows["PP_both_RNAs_no_components"] = cb.pcor(g(p, D), g(p, A), [g(r, D), g(r, A)], None)
    rows["RR"] = cb.pcor(g(r, D), g(r, A), [], X)
    rows["forward"] = cb.pcor(g(p, D), g(r, A), [g(r, D)], X)       # ALDH16A1 RNA -> DERA protein
    rows["reverse"] = cb.pcor(g(p, A), g(r, D), [g(r, A)], X)       # DERA RNA -> ALDH16A1 protein
    rows["control_forward_HPRT1"] = cb.pcor(g(p, H), g(r, A), [g(r, H)], X)
    rows["control_PP_HPRT1"] = cb.pcor(g(p, H), g(p, A), [g(r, H), g(r, A)], X)
    return rows


def spearman(x, y):
    ok = np.isfinite(x) & np.isfinite(y)
    return int(ok.sum()), float(spearmanr(x[ok], y[ok])[0])


tumor_rows, scans_fwd, scans_rev, scans_prot = [], {}, {}, {}
att_rows, att_all = [], []
for c in cb.COHORTS:
    r, p = cb.cptac_cohort(c, "Tumor")
    X = cb.cptac_covariates(r, p)
    for model, (n, rho) in pair_models(r, p, X).items():
        tumor_rows.append([c, model, n, rho])
    for model, (x, y) in {"raw_DERAprot_DERArna": (p[D], r[D]), "raw_DERAprot_ALDH16A1rna": (p[D], r[A]),
                          "raw_DERAprot_ALDH16A1prot": (p[D], p[A]),
                          "raw_ALDH16A1prot_ALDH16A1rna": (p[A], r[A])}.items():
        n, rho = spearman(x.values.astype(float), y.values.astype(float))
        tumor_rows.append([c, model, n, rho])
    rf, _ = cb.cptac_filters(r, p)
    scans_fwd[c], _ = cb.scan_rna(p[D].values, r[D].values, rf, X, cb.CPTAC_RNA_MIN, exclude=[D])
    scans_rev[c], _ = cb.scan_rna(p[A].values, r[A].values, rf, X, cb.CPTAC_RNA_MIN, exclude=[A])
    scans_prot[c] = cb.scan_proteins(r[A].values, p, r, X, min_cov=0.7, min_n=30, exclude=[A])
    # dosage attenuation: copy number against RNA and protein of the same gene (with and without components)
    cn = pd.read_parquet(PREP / f"cptac_Tumor_{c}_cn.parquet")
    for gene in [D, A, H]:
        for cov, C in [("components", X), ("none", None)]:
            n1, cr = cb.pcor(r[gene].values, cn[gene].values, [], C)
            n2, cp = cb.pcor(p[gene].values, cn[gene].values, [], C)
            att_rows.append([c, gene, cov, n2, cr, cp, cr - cp])
    # proteome-wide attenuation without covariates, as a reference distribution
    has_cn = cn.notna().any(axis=1).values
    rc, pc_, cc = r.loc[has_cn], p.loc[has_cn], cn.loc[has_cn]
    genes = [g for g in pc_.columns if g in rc.columns and g in cc.columns and pc_[g].notna().mean() >= 0.7
             and cc[g].notna().all()]
    cr_all = cc[genes].rank().corrwith(rc[genes].rank(), method="pearson")
    cp_all = pd.Series({g: spearmanr(cc[g], pc_[g], nan_policy="omit")[0] for g in genes})
    att_all.append(pd.DataFrame({"cohort": c, "gene": genes, "cn_rna": cr_all.reindex(genes).values,
                                 "cn_prot": cp_all.reindex(genes).values}))
    print(c, len(r), flush=True)

tum = pd.DataFrame(tumor_rows, columns=["cohort", "model", "n", "rho"])
write_tsv(tum, "tumor_pair_models.tsv")


def median_scan(scans, name, descending=True):
    M = pd.DataFrame(scans)
    full = M.dropna()
    med = full.median(axis=1).sort_values(ascending=not descending, kind="mergesort")
    out = pd.DataFrame({"gene": med.index, "median_rho": med.values, "rank": np.arange(1, len(med) + 1)})
    out["cohorts"] = full.shape[1]
    write_tsv(out, f"scan_{name}.tsv")
    per = M.loc[med.index].reset_index(names="gene")
    write_tsv(per, f"scan_{name}_per_cohort.tsv")
    return out


fwd = median_scan(scans_fwd, "DERAprot_by_rna")
rev = median_scan(scans_rev, "ALDH16A1prot_by_rna")
prot = median_scan(scans_prot, "ALDH16A1rna_by_protein")
for name, tab, gene in [("forward", fwd, A), ("reverse", rev, D), ("protein_side", prot, D),
                        ("protein_side_HPRT1", prot, H)]:
    row = tab[tab.gene == gene].iloc[0]
    print(name, gene, int(row["rank"]), len(tab), round(row.median_rho, 4))

# leave-one-cohort-out rank of ALDH16A1 RNA for DERA protein
M = pd.DataFrame(scans_fwd).dropna()
loo = []
for c in cb.COHORTS:
    med = M.drop(columns=c).median(axis=1).sort_values(ascending=False, kind="mergesort")
    loo.append([c, int(med.index.get_loc(A)) + 1, len(med), float(med[A])])
write_tsv(pd.DataFrame(loo, columns=["left_out", "rank", "tested", "median_rho"]), "scan_forward_leave_one_out.tsv")

att = pd.DataFrame(att_rows, columns=["cohort", "gene", "covariates", "n", "cn_rna", "cn_prot", "attenuation"])
write_tsv(att, "tumor_cn_attenuation.tsv")
aa = pd.concat(att_all, ignore_index=True)
aa["attenuation"] = aa.cn_rna - aa.cn_prot
med = aa.groupby("gene").agg(cohorts=("cohort", "nunique"), attenuation=("attenuation", "median"),
                             cn_rna=("cn_rna", "median"), cn_prot=("cn_prot", "median")).reset_index()
med = med[med.cohorts == len(cb.COHORTS)].copy()
med["percentile"] = med.attenuation.rank(pct=True) * 100
write_tsv(med.sort_values("gene"), "tumor_cn_attenuation_all_genes.tsv")

# adjacent normal tissue (no components; sets with at least 25 cases)
nrows = []
for c in cb.NORMALS:
    r, p = cb.cptac_cohort(c, "Normal")
    if len(r) < 25:
        continue
    for model, (n, rho) in pair_models(r, p, None).items():
        if "no_components" in model:
            continue
        nrows.append([c, model, n, rho])
write_tsv(pd.DataFrame(nrows, columns=["cohort", "model", "n", "rho"]), "normal_pair_models.tsv")
print("done")
