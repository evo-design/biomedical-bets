"""Step 4. GBP1 in whole human islets (bulk RNA-seq) after inflammatory cytokines or ER stress.

GSE310965 (20 donors, vehicle vs pro-inflammatory cytokines; values are the deposited batch-corrected, variance-
stabilised normalised counts on a log2-like scale): paired difference per donor, one-sample t-test, BH-FDR over all
genes, genome-wide rank by the mean difference.
GSE205853 (4 donors; raw counts): log2(CPM + 1), treated arms averaged per donor minus untreated; the high-dose arms
(IL-1beta + IFN-gamma, with or without TNF) are the main contrast, all four arms a sensitivity check.
GSE251911 (raw counts): thapsigargin vs DMSO (10 donors) and IL-1beta + IFN-gamma vs untreated (19 donors), paired
log2(CPM + 1) differences, t-test, genome-wide rank among genes with mean CPM >= 1; ER-stress controls (HSPA5, DDIT3)
and interferon-stimulated genes reported alongside.

Outputs: results/bulk_islets.tsv (one row per dataset x contrast x gene), results/bulk_gbp1_per_donor.tsv,
         results/bulk_gse251911_genes_per_donor.tsv
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import pandas as pd
import scipy.stats as st
from statsmodels.stats.multitest import multipletests

from common import DL, RES, log

ENS = {"GBP1": "ENSG00000117228", "CXCL10": "ENSG00000169245", "STAT1": "ENSG00000115415", "GBP5": "ENSG00000154451",
       "HSPA5": "ENSG00000044574", "DDIT3": "ENSG00000175197", "CD274": "ENSG00000120217", "INS": "ENSG00000254647",
       "IRF1": "ENSG00000125347"}
rows, donors, genes_pd = [], [], []

# ---------------- GSE310965
x = pd.read_excel(DL / "geo" / "GSE310965_Salmon_Batch-Corrected_Normalized_Counts_PIC_and_Vehicle.xlsx", index_col=0)
x = x[~x.index.duplicated()]
ids = sorted({c.rsplit("_", 1)[0] for c in x.columns})
ids = [d for d in ids if f"{d}_VEH" in x.columns and f"{d}_PIC" in x.columns]
d = pd.DataFrame({i: x[f"{i}_PIC"] - x[f"{i}_VEH"] for i in ids})
d = d[d.notna().all(axis=1)]
t = st.ttest_1samp(d.to_numpy(), 0, axis=1)
q = multipletests(np.nan_to_num(t.pvalue, nan=1.0), method="fdr_bh")[1]
res = pd.DataFrame({"mean": d.mean(axis=1), "p": t.pvalue, "q": q, "n_up": (d > 0).sum(axis=1)}, index=d.index)
res["rank"] = res["mean"].rank(ascending=False, method="min")
for g_ in ["GBP1", "CXCL10", "CXCL9", "IDO1", "STAT1", "CD274", "PSMB9", "BST2"]:
    r = res.loc[g_]
    rows.append(dict(dataset="GSE310965", contrast="cytokines vs vehicle", gene=g_, n=len(ids), log2fc=r["mean"],
                     p=r.p, q=r.q, n_up=int(r.n_up), rank=int(r["rank"]), n_genes=len(res)))
for i in ids:
    donors.append(dict(dataset="GSE310965", donor=i, ctrl=x.loc["GBP1", f"{i}_VEH"], trt=x.loc["GBP1", f"{i}_PIC"],
                       scale="vst"))
log("GSE310965 GBP1", res.loc["GBP1"].round(4).to_dict(), "genes above GBP1:",
    list(res[res["mean"] > res.loc["GBP1", "mean"]].sort_values("mean", ascending=False).index))

# ---------------- GSE205853
c = pd.read_csv(DL / "geo" / "GSE205853_Bulk_RNASeq_count.matrix.txt.gz", sep="\t", index_col=0)
c.index = c.index.str.replace(r"\.\d+$", "", regex=True)
c = c.groupby(level=0).sum()
lc = np.log2(c / c.sum() * 1e6 + 1)
ids = sorted({k.split("_")[0] for k in c.columns})
for arms, lab in [(["2cyt-hi", "3cyt-hi"], "high-dose cytokines vs untreated"),
                  (["2cyt-hi", "3cyt-hi", "2cyt-lo", "3cyt-lo"], "all cytokine arms vs untreated")]:
    fc = {}
    for i in ids:
        u = [k for k in c.columns if k.startswith(i + "_untreated")]
        tr = [k for k in c.columns if k.startswith(i + "_") and k.split("_")[1] in arms]
        if u and tr:
            fc[i] = lc.loc[ENS["GBP1"], tr].mean() - lc.loc[ENS["GBP1"], u].mean()
            if lab.startswith("high"):
                donors.append(dict(dataset="GSE205853", donor=i, ctrl=lc.loc[ENS["GBP1"], u].mean(),
                                   trt=lc.loc[ENS["GBP1"], tr].mean(), scale="log2(CPM+1)"))
    v = np.array(list(fc.values()))
    rows.append(dict(dataset="GSE205853", contrast=lab, gene="GBP1", n=len(v), log2fc=v.mean(),
                     p=st.ttest_1samp(v, 0).pvalue, n_up=int((v > 0).sum()), per_donor=";".join(f"{z:.3f}" for z in v)))
log("GSE205853", rows[-2:])

# ---------------- GSE251911
for fname, ctrl, trt, lab in [("GSE251911_ERS_RNA-seq_Raw_Count_Matrix.txt.gz", "DMSO", "Thapsigargin", "thapsigargin vs DMSO"),
                              ("GSE251911_CYT_RNA-seq_Raw_Count_Matrix.txt.gz", "Untreated", "Cytokines",
                               "IL-1beta + IFN-gamma vs untreated")]:
    c = pd.read_csv(DL / "geo" / fname, sep="\t", index_col=0)
    c = c[~c.index.duplicated()]
    cp = c / c.sum() * 1e6
    ids = sorted({k.split("_")[1] for k in c.columns}, key=int)
    ids = [i for i in ids if f"Islet_{i}_24Hr_{ctrl}" in c.columns and f"Islet_{i}_24Hr_{trt}" in c.columns]
    C = cp[[f"Islet_{i}_24Hr_{ctrl}" for i in ids]].to_numpy()
    T = cp[[f"Islet_{i}_24Hr_{trt}" for i in ids]].to_numpy()
    D = np.log2(T + 1) - np.log2(C + 1)
    expressed = (np.hstack([C, T]).mean(axis=1) >= 1)
    mfc = pd.Series(D.mean(axis=1), index=cp.index)
    fe = mfc[expressed]
    for g_, e in ENS.items():
        k = cp.index.get_loc(e)
        rows.append(dict(dataset="GSE251911", contrast=lab, gene=g_, n=len(ids), log2fc=D[k].mean(),
                         fold=2 ** D[k].mean(), p=st.ttest_1samp(D[k], 0).pvalue, n_up=int((D[k] > 0).sum()),
                         ctrl_mean_cpm=C[k].mean(), trt_mean_cpm=T[k].mean(),
                         rank=int((fe > mfc[e]).sum()) + 1 if expressed[k] else np.nan, n_genes=int(expressed.sum())))
    k = cp.index.get_loc(ENS["GBP1"])
    for j, i in enumerate(ids):
        donors.append(dict(dataset=f"GSE251911 {lab}", donor=i, ctrl=C[k, j], trt=T[k, j], scale="CPM"))
    for g_, e in ENS.items():
        k = cp.index.get_loc(e)
        for j, i in enumerate(ids):
            genes_pd.append(dict(contrast=lab, gene=g_, donor=i, log2fc=D[k, j]))

R = pd.DataFrame(rows)
R.to_csv(RES / "bulk_islets.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(donors).to_csv(RES / "bulk_gbp1_per_donor.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(genes_pd).to_csv(RES / "bulk_gse251911_genes_per_donor.tsv", sep="\t", index=False, float_format="%.6g")
with pd.option_context("display.width", 250, "display.max_columns", 20):
    log(R.round(4).to_string())
log("DONE")
