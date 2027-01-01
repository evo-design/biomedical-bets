"""CPTAC colon tumours (cBioPortal coad_cptac_2019): RAS hotspot status against CKB and SLC6A8 RNA and CKB protein.

Sequenced samples only. RAS = KRAS or NRAS missense at codon 12, 13, 59, 61, 117 or 146; BRAF V600 = codon 600.
Mann-Whitney AUC (RAS against all others) and rank-based partial correlation adjusted for EPCAM and KRT8 from the
same assay (RNA or protein; tumour epithelial content), then the CKB comparisons again without BRAF V600 tumours.
SLC6A8 protein is not quantified in this cohort. Writes results/cptac_tests.tsv and results/cptac_table.tsv.
"""
import json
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
D = DATA / "ras-creatine-selection" / "dl" / "cbio"
G = {1152: "CKB", 6535: "SLC6A8", 4072: "EPCAM", 3856: "KRT8", 5788: "PTPRC", 2593: "GAMT", 2628: "GATM"}

seq = set(json.load(open(D / "coad_sequenced.json")))
mu = pd.DataFrame(json.load(open(D / "coad_mut.json")))
mu["codon"] = mu.proteinChange.map(codon)
ras = set(mu.loc[mu.entrezGeneId.isin([3845, 4893]) & mu.codon.isin(HOT_CODONS) & (mu.mutationType == "Missense_Mutation"), "sampleId"])
braf = set(mu.loc[(mu.entrezGeneId == 673) & (mu.codon == 600), "sampleId"])


def table(name):
    x = pd.DataFrame(json.load(open(D / name)))
    x["g"] = x.entrezGeneId.map(G)
    t = x.pivot_table(index="sampleId", columns="g", values="value", aggfunc="mean")
    t = t[t.index.isin(seq)].copy()
    t["RAS"] = t.index.isin(ras).astype(int)
    t["BRAF"] = t.index.isin(braf).astype(int)
    return t


rows = []
for assay, fname in (("RNA", "coad_rna.json"), ("protein", "coad_prot.json")):
    t = table(fname)
    for gene in ("CKB", "SLC6A8"):
        if gene not in t or t[gene].notna().sum() < 20:
            continue
        for subset, tt in (("all", t), ("no_BRAF_V600", t[t.BRAF == 0])):
            a = auc(tt, "RAS", gene)
            r = partial_rank(tt, "RAS", gene, ["EPCAM", "KRT8"])
            rows.append(dict(assay=assay, gene=gene, subset=subset, n=r["n"], n_ras=a["n1"], n_other=a["n0"],
                             auc=a["auc"], auc_p=a["p"], partial_r=r["r"], partial_p=r["p"], lo=r["lo"], hi=r["hi"],
                             n_braf=int(tt.BRAF.sum())))
    if assay == "RNA":
        t["group"] = "Neither"
        t.loc[t.BRAF == 1, "group"] = "BRAF V600"
        t.loc[t.RAS == 1, "group"] = "RAS"
        t[["RAS", "BRAF", "group", "CKB", "SLC6A8"]].sort_index().to_csv(RES / "cptac_table.tsv", sep="\t", float_format="%.5f")
res = pd.DataFrame(rows)
res.to_csv(RES / "cptac_tests.tsv", sep="\t", index=False, float_format="%.6g")
print(res.round(4).to_string(index=False))
