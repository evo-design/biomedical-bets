"""Step 5. IL18BP, IL18 and GBP1 in whole human islets (bulk RNA-seq) after inflammatory cytokines.

GSE310965 (20 donors, vehicle vs pro-inflammatory cytokines; values are the deposited batch-corrected, variance-
stabilised normalised counts on a log2-like scale): paired difference per donor, one-sample t-test, rank of the mean
difference among all deposited genes (duplicate symbols averaged).
GSE205853 (4 donors; raw counts, Ensembl ids): log2(CPM + 1); the high-dose arms (IL-1beta + IFN-gamma, with or without
TNF) averaged per donor minus untreated; rank among genes with CPM >= 1 in at least 3 of the untreated and high-dose
samples.

Outputs: results/bulk_islets.tsv (dataset x gene), results/bulk_per_donor.tsv
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import pandas as pd
import scipy.stats as st

from common import DL, RES, log

ENS = {"IL18BP": "ENSG00000137496", "IL18": "ENSG00000150782", "GBP1": "ENSG00000117228",
       "IL18R1": "ENSG00000115604", "STAT1": "ENSG00000115415"}
rows, donors = [], []

# ---------------- GSE310965
x = pd.read_excel(DL / "geo" / "GSE310965_Salmon_Batch-Corrected_Normalized_Counts_PIC_and_Vehicle.xlsx", sheet_name=0)
x = x.rename(columns={x.columns[0]: "gene"}).dropna(subset=["gene"])
x["gene"] = x.gene.astype(str)
x = x.groupby("gene").mean(numeric_only=True)
ids = sorted({c.rsplit("_", 1)[0] for c in x.columns})
ids = [d for d in ids if f"{d}_VEH" in x.columns and f"{d}_PIC" in x.columns]
d = pd.DataFrame({i: x[f"{i}_PIC"] - x[f"{i}_VEH"] for i in ids})
mean = d.mean(axis=1)
for g in ["IL18BP", "IL18", "GBP1", "IL18R1", "STAT1"]:
    v = d.loc[g].to_numpy()
    rows.append(dict(dataset="GSE310965", gene=g, n=len(ids), log2fc=v.mean(), p=st.ttest_1samp(v, 0).pvalue,
                     n_up=int((v > 0).sum()), rank=int((mean > mean[g]).sum()) + 1, n_genes=int(mean.notna().sum())))
    for i in ids:
        donors.append(dict(dataset="GSE310965", gene=g, donor=i, ctrl=x.loc[g, f"{i}_VEH"], trt=x.loc[g, f"{i}_PIC"],
                           diff=x.loc[g, f"{i}_PIC"] - x.loc[g, f"{i}_VEH"], scale="vst"))
log("GSE310965 donors", len(ids))

# ---------------- GSE205853
c = pd.read_csv(DL / "geo" / "GSE205853_Bulk_RNASeq_count.matrix.txt.gz", sep="\t", index_col=0)
c.index = c.index.str.replace(r"\.\d+$", "", regex=True)
c = c.groupby(level=0).sum()
cpm = c / c.sum() * 1e6
lc = np.log2(cpm + 1)
cond = pd.Series(c.columns.str.split("_").str[1], index=c.columns)
donor = pd.Series(c.columns.str.split("_").str[0], index=c.columns)
hi = ["2cyt-hi", "3cyt-hi"]
keep = (cpm.loc[:, cond.isin(["untreated"] + hi)] >= 1).sum(axis=1) >= 3
diffs = {}
for dn in sorted(donor.unique()):
    u = [k for k in c.columns if donor[k] == dn and cond[k] == "untreated"]
    h = [k for k in c.columns if donor[k] == dn and cond[k] in hi]
    if len(u) != 1 or not h:
        raise SystemExit(f"GSE205853 design problem for donor {dn}")
    diffs[dn] = lc[h].mean(axis=1) - lc[u[0]]
    for g, e in ENS.items():
        donors.append(dict(dataset="GSE205853", gene=g, donor=dn, ctrl=cpm.loc[e, u[0]], trt=cpm.loc[e, h].mean(),
                           diff=diffs[dn][e], scale="CPM (diff in log2(CPM+1))"))
D = pd.DataFrame(diffs)
mk = D[keep].mean(axis=1)
for g, e in ENS.items():
    v = D.loc[e].to_numpy()
    rows.append(dict(dataset="GSE205853", gene=g, n=len(v), log2fc=v.mean(), p=st.ttest_1samp(v, 0).pvalue,
                     n_up=int((v > 0).sum()), rank=int((mk > mk[e]).sum()) + 1 if keep[e] else np.nan,
                     n_genes=int(keep.sum())))
R = pd.DataFrame(rows)
R.to_csv(RES / "bulk_islets.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(donors).to_csv(RES / "bulk_per_donor.tsv", sep="\t", index=False, float_format="%.6g")
log(R.round(4).to_string())
log("DONE")
