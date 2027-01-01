"""Does the corrected signature look like blocked IL-4 and IL-13 signaling in nasal epithelium?

GSE19182: differentiated human nasal epithelial cells from donors treated with IL-4, IL-13, or IFN-gamma, each with an
untreated control from the same donor (three donors per stimulus). Dupilumab blocks the shared IL-4 receptor alpha
chain, so a true dupilumab-minus-placebo change should run against the IL-13 and IL-4 responses, and the IFN-gamma
response serves as a negative control. Signature = mean within-donor log2 difference per gene (probes averaged per
gene symbol; multi-gene probes dropped).

Gene sets: (A) the genes of the 187 numeric Table E4 rows found in GSE19182; (B) all shared genes with an IL-13
response of at least 1 log2 unit in magnitude.

Writes results/external_summary.tsv and results/external_e4_genes.tsv.
"""
import gzip
import io

import numpy as np
import pandas as pd
from scipy.stats import binomtest, spearmanr

from common import D, RES, WORK, read_series_matrix, write_tsv

rows = []


def rec(k, v):
    rows.append((k, v))
    print(k, v, flush=True)


E, srows, series = read_series_matrix(D / "GSE19182_series_matrix.txt.gz")
titles = dict(zip(srows["!Sample_geo_accession"][0], srows["!Sample_title"][0]))
E.columns = [titles[c] for c in E.columns]
rec("ext_probes", E.shape[0])
rec("ext_arrays", E.shape[1])
with gzip.open(D / "GPL6244.annot.gz", "rt") as fh:
    lines = fh.readlines()
st = next(i for i, l in enumerate(lines) if l.startswith("ID\t"))
en = next((i for i, l in enumerate(lines) if l.startswith("!platform_table_end")), len(lines))
A6 = pd.read_csv(io.StringIO("".join(lines[st:en])), sep="\t", dtype=str, usecols=["ID", "Gene symbol"])
A6.columns = ["probe", "symbol"]
A6 = A6.dropna()
A6 = A6[~A6.symbol.str.contains("///")].set_index("probe")
E.index = E.index.astype(str)

PAIRS = {
    "IL13": [("02-D24-IL13", "03-D24-C"), ("05-D25-IL13", "06-D25-C"), ("08-D26-IL13", "09-D26-C")],
    "IL4": [("01-D24-IL4", "03-D24-C"), ("04-D25-IL4", "06-D25-C"), ("07-D26-IL4", "09-D26-C")],
    "IFNG": [("12-D21-IFNgamma", "13-D21-C"), ("16-D24-IFNgamma", "17-D24-C"), ("20-D25-IFNgamma", "21-D25-C")],
}
ext = pd.DataFrame({k: pd.concat([E[a] - E[b] for a, b in v], axis=1).mean(axis=1) for k, v in PAIRS.items()})
ext = ext.loc[ext.index.intersection(A6.index)]
ext["symbol"] = A6.loc[ext.index, "symbol"].values
ext = ext.groupby("symbol").mean()
rec("ext_genes", len(ext))
for g in ["POSTN", "CST1", "CDH26", "CCL26"]:
    rec(f"ext_il13_{g}", float(ext.loc[g, "IL13"]))

# corrected (paired limma) and printed SINUS-52 values
gw = pd.read_csv(WORK / "limma_genomewide.tsv.gz", sep="\t")
gw = gw[gw.symbol.notna() & ~gw.symbol.astype(str).str.contains("///")]
corr_sym = gw.groupby("symbol")[["logFC"]].mean()
le4 = pd.read_csv(RES / "limma_e4.tsv", sep="\t")
le4["artifact"] = le4.printed_dfc - le4.corrected_dfc
e4g = le4.groupby("gene")[["printed_dfc", "corrected_dfc", "artifact"]].mean()


def sp(x, y):
    r, p = spearmanr(x, y)
    return float(r), float(p)


A = e4g.join(ext, how="inner")
rec("setA_genes", len(A))
for col in ["corrected_dfc", "printed_dfc", "artifact"]:
    for stim in ["IL13", "IL4", "IFNG"]:
        r, p = sp(A[col], A[stim])
        rec(f"setA_rho_{col}_{stim}", r)
        rec(f"setA_p_{col}_{stim}", p)
J = corr_sym.join(ext, how="inner")
rec("shared_genes", len(J))
Bset = J[J.IL13.abs() >= 1]
rec("setB_genes", len(Bset))
for stim in ["IL13", "IL4", "IFNG"]:
    r, p = sp(Bset.logFC, Bset[stim])
    rec(f"setB_rho_corrected_{stim}", r)
    rec(f"setB_p_corrected_{stim}", p)
up = Bset[Bset.IL13 >= 1]
k = int((up.logFC < 0).sum())
rec("setB_il13_induced", len(up))
rec("setB_il13_induced_negative_corrected", k)
rec("setB_il13_induced_binomial_p", float(binomtest(k, len(up), 0.5).pvalue))
r, p = sp(J.logFC, J.IL13)
rec("all_shared_rho_corrected_IL13", r)
out = A.rename_axis("gene").reset_index()
out = out[["gene", "printed_dfc", "corrected_dfc", "artifact", "IL13", "IL4", "IFNG"]].sort_values("gene")
write_tsv(out, "external_e4_genes.tsv", float_format="%.6g")
b = Bset.rename_axis("gene").reset_index().rename(columns={"logFC": "corrected_dfc"})
write_tsv(b[["gene", "corrected_dfc", "IL13", "IL4", "IFNG"]].sort_values("gene"), "external_il13_genes.tsv",
          float_format="%.6g")
write_tsv(pd.DataFrame(rows, columns=["quantity", "value"]), "external_summary.tsv")
print("done")
