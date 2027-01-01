"""Step 1: build aligned RNA and protein tables from the public downloads (writes DATA/aldh16a1-dera/prep/).

CPTAC: for each tumor cohort and each adjacent normal set, cases with both a BCM proteome column and a Broad RNA
library; RNA is RSEM TPM of MANE Select genes. Gene-level BCM copy-number log2 ratios for the tumor cases.
Cell lines: CCLE and ProCan proteomes mapped to DepMap 24Q4 models, with lineage, CCLE ten-plex, and 10 protein
components; DepMap RNA (log2 TPM + 1), relative copy number, and absolute copy number for the same models.
About 5 minutes and 12 GB (the DepMap copy-number table is large).
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import zipfile

import numpy as np
import pandas as pd

import coabund as cb
from common import DL, PREP, write_tsv

PREP.mkdir(parents=True, exist_ok=True)
counts = []

# ------------------------------------------------------------------ CPTAC proteome and RNA
tables = {}
need = set()
for kind, cohorts in [("Tumor", cb.COHORTS), ("Normal", cb.NORMALS)]:
    s = cb.cptac_samples(kind)
    for c in cohorts:
        p = cb.read_cptac_protein(c, kind)
        w = s[(s.tissue == c) & s.id.isin(p.index)].set_index("id")
        tables[(kind, c)] = (w, p.loc[w.index])
        need |= set(w.sample_id)
rna = cb.read_cptac_rna(sorted(need))
for (kind, c), (w, p) in tables.items():
    r = rna.loc[w.sample_id.values]
    r.index = w.index
    r.index.name = p.index.name = "id"
    r.to_parquet(PREP / f"cptac_{kind}_{c}_rna.parquet")
    p.to_parquet(PREP / f"cptac_{kind}_{c}_prot.parquet")
    counts.append([f"cptac_{kind}", c, len(w), r.shape[1], p.shape[1]])
    print(kind, c, len(w), r.shape[1], p.shape[1], flush=True)

# ------------------------------------------------------------------ CPTAC gene-level copy number (BCM WES log2 ratio)
names = cb.ens_to_symbol()
cnv_file = {"BRCA": "BRCA", "CCRCC": "ccRCC", "COAD": "COAD", "GBM": "GBM", "HNSCC": "HNSCC", "LSCC": "LSCC",
            "LUAD": "LUAD", "OV": "HGSC", "PDAC": "PDAC", "UCEC": "UCEC"}
with zipfile.ZipFile(DL / "pdc" / "CNV_BCM_v1.zip") as z:
    for c, f in cnv_file.items():
        x = pd.read_table(z.open(f"CNV_BCM_v1/{f}_WES_CNV_gene_ratio_log2.txt"), index_col=0)
        x.index = [names.get(str(j).split(".")[0], j) for j in x.index]
        x = x[~x.index.duplicated(keep=False)].T
        ids = pd.read_parquet(PREP / f"cptac_Tumor_{c}_prot.parquet", columns=[]).index
        x = x.reindex(ids).astype("float32")
        x.index.name = "id"
        x.to_parquet(PREP / f"cptac_Tumor_{c}_cn.parquet")
        counts.append(["cptac_cn", c, int(x.notna().any(axis=1).sum()), x.shape[1], 0])

# ------------------------------------------------------------------ cell-line proteomes
model = pd.read_csv(DL / "depmap" / "Model.csv", low_memory=False)


def components(P, k=10):
    """Top k left singular vectors of the z-scored protein matrix (missing set to 0)."""
    y = P.to_numpy(dtype=float)
    mu, sd = np.nanmean(y, axis=0), np.nanstd(y, axis=0)
    keep = np.isfinite(sd) & (sd > 0)
    y = np.nan_to_num((y[:, keep] - mu[keep]) / sd[keep])
    u = np.linalg.svd(y, full_matrices=False)[0][:, :k]
    return pd.DataFrame(u, index=P.index, columns=[f"pc{i}" for i in range(1, k + 1)])


# CCLE (Nusinow et al. 2020): one column per sample, '<CCLE name>_TenPxNN'
raw = pd.read_csv(DL / "ccle" / "protein_quant_current_normalized.csv.gz", low_memory=False)
samp = [c for c in raw.columns if "_TenPx" in c and not c.endswith("_Peptides")]
raw = raw.dropna(subset=["Gene_Symbol"])
raw["nobs"] = raw[samp].notna().sum(axis=1)
raw = raw.sort_values("nobs", ascending=False, kind="mergesort").drop_duplicates("Gene_Symbol")
ccle = raw.set_index("Gene_Symbol")[samp].T.astype(float)
ccle.columns.name = None
by_name = model.dropna(subset=["CCLEName"]).drop_duplicates("CCLEName", keep=False).set_index("CCLEName").ModelID
ccle_meta = pd.DataFrame({"key": ccle.index, "model": ccle.index.str.rsplit("_", n=1).str[0].map(by_name).values,
                          "batch": ccle.index.str.split("_").str[-1]}, index=ccle.index)
ccle_meta = ccle_meta.join(components(ccle))

# ProCan (Goncalves et al. 2022): rows '<Sanger model id>;<name>', columns '<UniProt>;<entry name>'
pc = pd.read_table(DL / "procan" / "ProCan-DepMapSanger_protein_matrix_8498_averaged.txt", index_col=0,
                   low_memory=False)
acc2sym = cb.uniprot_to_symbol()
pc.columns = [acc2sym.get(str(c).split(";")[0]) for c in pc.columns]
pc = pc.loc[:, [c is not None for c in pc.columns]]
pc = pc.loc[:, ~pd.Index(pc.columns).duplicated(keep=False)].apply(pd.to_numeric, errors="coerce")
by_sanger = model.dropna(subset=["SangerModelID"]).drop_duplicates("SangerModelID", keep=False)
by_sanger = by_sanger.set_index("SangerModelID").ModelID
pc_meta = pd.DataFrame({"key": pc.index, "model": pc.index.str.split(";").str[0].map(by_sanger).values,
                        "batch": "none"}, index=pc.index)
pc_meta = pc_meta.join(components(pc))

# DepMap RNA (log2 TPM + 1) for every model of either proteome
rna = pd.read_csv(DL / "depmap" / "OmicsExpressionProteinCodingGenesTPMLogp1.csv", index_col=0)
rna.columns = [c.split(" (")[0] for c in rna.columns]
rna = rna.loc[:, ~rna.columns.duplicated(keep=False)]
models = sorted(set(ccle_meta.model.dropna()) | set(pc_meta.model.dropna()))
rna = rna.loc[rna.index.intersection(models)].astype("float32")
rna.index.name = "ModelID"
rna.to_parquet(PREP / "depmap_rna.parquet")

mi = model.set_index("ModelID")
ccle_patients = set(mi.reindex(ccle_meta.model.dropna()).PatientID.dropna())
for name, meta, prot in [("CCLE", ccle_meta, ccle), ("ProCan", pc_meta, pc)]:
    f = meta[meta.model.isin(rna.index)].copy()
    f["patient"] = f.model.map(mi.PatientID)
    f["lineage"] = f.model.map(mi.OncotreeLineage)
    f["cell_line"] = f.model.map(mi.StrippedCellLineName)
    f = f.dropna(subset=["patient", "lineage"])
    if name == "ProCan":
        f = f[~f.patient.isin(ccle_patients)]
    f = f.drop_duplicates("patient")
    P = prot.loc[f.key].astype("float32")
    P.index = f.model.values
    f = f.set_index("model")
    f.index.name = P.index.name = "ModelID"
    f.to_parquet(PREP / f"lines_{name}_meta.parquet")
    P.to_parquet(PREP / f"lines_{name}_prot.parquet")
    counts.append([f"lines_{name}", "all", len(f), int(rna.shape[1]), P.shape[1]])
    print(name, len(f), P.shape, flush=True)

# DepMap copy number (relative, and absolute for the two genes)
cn = pd.read_csv(DL / "depmap" / "OmicsCNGene.csv", index_col=0)
cn.columns = [c.split(" (")[0] for c in cn.columns]
cn = cn.loc[:, ~cn.columns.duplicated(keep=False)]
cn = cn.loc[cn.index.intersection(models)].astype("float32")
cn.index.name = "ModelID"
cn.to_parquet(PREP / "depmap_cn.parquet")
ab = pd.read_csv(DL / "depmap" / "OmicsAbsoluteCNGene.csv", index_col=0,
                 usecols=lambda c: c in ("Unnamed: 0", "") or c.split(" (")[0] in ("ALDH16A1", "DERA"))
ab.columns = [c.split(" (")[0] for c in ab.columns]
ab.index.name = "ModelID"
ab.loc[ab.index.intersection(models)].to_parquet(PREP / "depmap_abs_cn.parquet")

write_tsv(pd.DataFrame(counts, columns=["table", "set", "samples", "rna_genes", "proteins"]), "prep_counts.tsv")
print("done")
