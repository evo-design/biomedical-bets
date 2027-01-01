"""TCGA colorectal tumours: RAS hotspot status against CKB and SLC6A8 RNA.

Primary tumours (sample type 01) of COAD and READ with both EB++ RNA and MC3 calls, one per patient (first barcode).
RAS = a KRAS or NRAS missense call at codon 12, 13, 59, 61, 117 or 146; BRAF V600 = any coding call at codon 600.
Rank-based partial correlation of RAS status with each gene, adjusted for ABSOLUTE purity, an epithelial score (mean
log2 RNA of EPCAM, KRT8, KRT18 and KRT19), PTPRC RNA, sex and rectal origin; also crude, and without BRAF V600 tumours.
Writes results/tcga_tests.tsv and results/tcga_table.tsv (the per-tumour values plotted in Fig. 1).
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import DATA  # noqa: E402
from common import HOT_CODONS, codon, partial_rank, auc  # noqa: E402

A = Path(__file__).resolve().parent
RES = A / "results"
RES.mkdir(exist_ok=True)
I = DATA / "ras-creatine-selection" / "intermediate"

si = pd.read_csv(I / "tcga_samples.tsv", sep="\t", dtype={"sample_type_code": str})
si = si[(si.sample_type_code == "01") & si.cancer_type.isin(["COAD", "READ"]) & si.has_expr & si.has_mut]
si = si.sort_values("sample").drop_duplicates("patient")
E = pd.read_csv(I / "tcga_expr.tsv", sep="\t", index_col=0)
M = pd.read_csv(I / "tcga_mc3_genes.tsv", sep="\t")
M["codon"] = M.protein.map(codon)
ras = set(M.loc[M.gene.isin(["KRAS", "NRAS"]) & M.codon.isin(HOT_CODONS) & (M.vclass == "Missense_Mutation"), "sample"])
braf = set(M.loc[(M.gene == "BRAF") & (M.codon == 600), "sample"])

d = si.set_index("sample")[["patient", "cancer_type", "gender", "purity"]].join(E, how="inner")
d["RAS"] = d.index.isin(ras).astype(int)
d["BRAF"] = d.index.isin(braf).astype(int)
d["epi"] = d[["EPCAM", "KRT8", "KRT18", "KRT19"]].mean(axis=1)
d["male"] = (d.gender.astype(str).str.upper() == "MALE").astype(int)
d["READ"] = (d.cancer_type == "READ").astype(int)
covs = ["purity", "epi", "PTPRC", "male", "READ"]

rows = []
for subset, dd in (("all", d), ("no_BRAF_V600", d[d.BRAF == 0])):
    for gene in ("CKB", "SLC6A8"):
        for adj, cv in (("crude", []), ("adjusted", covs)):
            r = partial_rank(dd, "RAS", gene, cv)
            a = auc(dd, "RAS", gene)
            rows.append(dict(subset=subset, gene=gene, adjustment=adj, **r, auc=a["auc"], auc_p=a["p"],
                             median_ras=a["med1"], median_other=a["med0"]))
res = pd.DataFrame(rows)
res.to_csv(RES / "tcga_tests.tsv", sep="\t", index=False, float_format="%.6g")
print(res.round(4).to_string(index=False))

d["group"] = "Neither"
d.loc[d.BRAF == 1, "group"] = "BRAF V600"
d.loc[d.RAS == 1, "group"] = "RAS"
print("groups:", d.group.value_counts().to_dict(), "| RAS and BRAF both:", int(((d.RAS == 1) & (d.BRAF == 1)).sum()))
d[["cancer_type", "purity", "RAS", "BRAF", "group", "CKB", "SLC6A8"]].sort_index().to_csv(
    RES / "tcga_table.tsv", sep="\t", float_format="%.5f")
