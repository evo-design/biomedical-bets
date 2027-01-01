#!/usr/bin/env python3
"""Step 01: extract the tables this bet needs from the large public matrices (SLURM, via 01_compute.sbatch).

Writes to DATA/myh10-myh9/extract/:
  gene_effect.parquet   DepMap 24Q4 Chronos gene effect, all CRISPR-screened models (genes as plain symbols)
  expression.parquet    DepMap 24Q4 protein-coding expression, log2(TPM+1), all models with RNA
  models.tsv            one row per DepMap model: annotation, membership flags, MYH9 and MYH10 relative copy number,
                        the 17p arm dosage (median relative copy number of 17p protein-coding genes), CRISPR-inferred
                        growth rate, screen libraries, ProCan MYH10 and MYH9 protein, and the mean effect of the
                        Achilles common-essential control genes
  demeter2.parquet      DEMETER2 combined RNAi gene scores, rows mapped to DepMap models by CCLE name
  cmp_rna_sel.tsv       Cell Model Passports RNA-seq rows for a few genes, all models; the rsem_tpm column holds
                        log2(TPM + 1), which the script checks (TPM recovered from it sums to about 10^6 per profile)
  meta.json             counts used in the README (17p genes, matrix shapes)

OmicsCNGene in DepMap 24Q4 is the copy number relative to ploidy (not log-transformed); the script checks this.
"""
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

DM = PUBLIC / "data" / "depmap_24q4"
DL = DATA / "myh10-myh9" / "dl"
OUT = DATA / "myh10-myh9" / "extract"
OUT.mkdir(parents=True, exist_ok=True)
MYH10_ACC, MYH9_ACC = "P35580", "P35579"  # UniProt accessions in the ProCan matrix
CMP_GENES = ["MYH10", "MYH9", "MYH14", "MKI67", "DDX3X", "DDX3Y", "SMARCA4", "SMARCA2"]


def log(*a):
    print(*a, flush=True)


def sym(c):
    return re.sub(r" \(\d+\)$", "", c)


def read_matrix(path, keep=None):
    head = pd.read_csv(path, nrows=0).columns
    if keep is None:
        x = pd.read_csv(path, index_col=0)
    else:
        use = [0] + [i for i, c in enumerate(head) if i > 0 and sym(c) in keep]
        x = pd.read_csv(path, index_col=0, usecols=use)
    x.columns = [sym(c) for c in x.columns]
    if x.columns.duplicated().any():
        dup = sorted(set(x.columns[x.columns.duplicated()]))
        log(f"warning: {path.name}: {len(dup)} duplicated symbols, first kept: {dup[:5]}")
        x = x.loc[:, ~x.columns.duplicated()]
    x.index = x.index.astype(str)
    x.index.name = "ModelID"
    return x.sort_index()


meta = {}
mt = pd.read_csv(DM / "Model.csv", low_memory=False).set_index("ModelID").sort_index()

# ---------------------------------------------------------------- 17p protein-coding genes (DepMap Gene.csv, HGNC)
gt = pd.read_csv(DL / "depmap_24q4" / "Gene.csv", low_memory=False)
gt = gt[gt["locus_group"] == "protein-coding gene"]
arm = gt.set_index("symbol")["location"].astype(str).str.extract(r"^(\d+[pq]|[XY][pq])")[0]
g17p = sorted(set(arm[arm == "17p"].index))
log("protein-coding genes on 17p:", len(g17p), "| MYH10:", arm.get("MYH10"), "| MYH9:", arm.get("MYH9"))
if arm.get("MYH10") != "17p" or arm.get("MYH9") != "22q":
    raise SystemExit("unexpected arm assignment for MYH10 or MYH9")

# ---------------------------------------------------------------- DepMap matrices
log("CRISPR gene effect")
ge = read_matrix(DM / "CRISPRGeneEffect.csv")
ge.to_parquet(OUT / "gene_effect.parquet")
log("expression")
ex = read_matrix(DM / "OmicsExpressionProteinCodingGenesTPMLogp1.csv")
ex.to_parquet(OUT / "expression.parquet")
log("copy number (17p genes, MYH9, MYH10)")
cn = read_matrix(DM / "OmicsCNGene.csv", keep=set(g17p) | {"MYH9", "MYH10"})
med = float(np.nanmedian(cn.values))
if not 0.8 < med < 1.2:
    raise SystemExit(f"OmicsCNGene median {med}: not the relative copy ratio")
c17 = [g for g in g17p if g in cn.columns]
meta.update(n_17p_genes_hgnc=len(g17p), n_17p_genes_in_cn=len(c17), gene_effect_shape=list(ge.shape),
            expression_shape=list(ex.shape), cn_models=int(cn.shape[0]))
sig = pd.read_csv(DM / "OmicsSignatures.csv", index_col=0)

# ---------------------------------------------------------------- per-model table
ids = sorted(set(mt.index) | set(ge.index) | set(ex.index) | set(cn.index))
M = pd.DataFrame(index=pd.Index(ids, name="ModelID"))
for col in ("CellLineName", "StrippedCellLineName", "CCLEName", "SangerModelID", "PatientID", "OncotreeLineage",
            "OncotreePrimaryDisease", "OncotreeSubtype"):
    M[col] = mt[col].reindex(ids).values
M["in_model"] = M.index.isin(set(mt.index))
M["crispr"] = M.index.isin(set(ge.index))
M["rna"] = M.index.isin(set(ex.index))
M["in_cn"] = M.index.isin(set(cn.index))
M["in_sig"] = M.index.isin(set(sig.index))
M["cn_MYH9"] = cn["MYH9"].reindex(ids).values
M["cn_MYH10"] = cn["MYH10"].reindex(ids).values
M["arm17p"] = cn[c17].median(axis=1).reindex(ids).values
gr = pd.read_csv(DL / "depmap_24q4" / "CRISPRInferredModelGrowthRate.csv", index_col=0)
M["growth"] = gr.apply(pd.to_numeric, errors="coerce").mean(axis=1).reindex(ids).values
sm = pd.read_csv(DL / "depmap_24q4" / "CRISPRScreenMap.csv")
libs = {}
for s, m in zip(sm["ScreenID"], sm["ModelID"]):
    libs.setdefault(m, set()).add(str(s).split(".")[-1][:2])
M["libraries"] = [";".join(sorted(libs.get(m, set()))) for m in ids]
ce = [sym(g) for g in pd.read_csv(DL / "depmap_24q4" / "AchillesCommonEssentialControls.csv")["Gene"]]
ce = [g for g in ce if g in ge.columns]
M["ce_mean_effect"] = ge[ce].mean(axis=1).reindex(ids).values
meta["n_common_essential_genes"] = len(ce)

# ProCan (Gonçalves et al. 2022): averaged matrix, rows "SIDM...;name", columns "ACCESSION;ENTRY_NAME"
pf = DL / "procan" / "ProCan-DepMapSanger_protein_matrix_8498_averaged.txt"
hdr = pd.read_csv(pf, sep="\t", nrows=0).columns
pcols = {acc: [c for c in hdr[1:] if c.split(";")[0] == acc] for acc in (MYH10_ACC, MYH9_ACC)}
if any(len(v) != 1 for v in pcols.values()):
    raise SystemExit(f"expected one ProCan column per accession, got {pcols}")
pc = pd.read_csv(pf, sep="\t", index_col=0, usecols=[hdr[0], pcols[MYH10_ACC][0], pcols[MYH9_ACC][0]])
pc.index = pc.index.str.split(";").str[0]
pc.columns = [c.split(";")[0] for c in pc.columns]
s2m = {s: m for m, s in zip(mt.index, mt["SangerModelID"]) if isinstance(s, str)}
meta["procan_lines"] = int(len(pc))
pc = pc[pc.index.map(lambda s: s in s2m)]
pc.index = [s2m[s] for s in pc.index]
pc = pc.groupby(level=0).mean()
M["procan_profiled"] = M.index.isin(set(pc.index))
M["prot_MYH10"] = pc[MYH10_ACC].reindex(ids).values
M["prot_MYH9"] = pc[MYH9_ACC].reindex(ids).values
M.to_csv(OUT / "models.tsv", sep="\t", float_format="%.8g")
log("models:", M.shape, "| ProCan lines mapped:", int(M.procan_profiled.sum()))

# ---------------------------------------------------------------- DEMETER2 combined RNAi
log("DEMETER2")
d2 = pd.read_csv(DL / "demeter2" / "D2_combined_gene_dep_scores.csv", index_col=0)
d2.index = d2.index.str.replace(r" \(\d+\)$", "", regex=True)
d2 = d2[~d2.index.duplicated()]
c2m = {c: m for m, c in zip(mt.index, mt["CCLEName"]) if isinstance(c, str)}
d2.columns = [c2m.get(c) for c in d2.columns]
d2 = d2.loc[:, [c is not None for c in d2.columns]].T.groupby(level=0).mean()
d2.index.name = "ModelID"
d2.sort_index().to_parquet(OUT / "demeter2.parquet")
meta["demeter2_shape"] = list(d2.shape)

# ---------------------------------------------------------------- Cell Model Passports RNA-seq (streamed)
log("Cell Model Passports RNA-seq")
parts, nrow, tpm_sum = [], 0, None
for ch in pd.read_csv(DL / "cmp" / "rnaseq_latest.csv.gz", chunksize=2_000_000,
                      usecols=["dataset_id", "model_id", "gene_symbol", "rsem_tpm", "data_source", "duplicate"]):
    nrow += len(ch)
    parts.append(ch[ch.gene_symbol.isin(CMP_GENES)])
    prof = (2.0 ** ch.rsem_tpm - 1).groupby([ch.dataset_id, ch.model_id]).sum()
    tpm_sum = prof if tpm_sum is None else tpm_sum.add(prof, fill_value=0)
rna = pd.concat(parts)
if rna.empty:
    raise SystemExit("no Cell Model Passports RNA rows for the selected genes")
# rsem_tpm is published as log2(TPM + 1): undoing the log must give profiles whose TPM sums to about one million
med_sum = float(tpm_sum.median())
if not 0.9e6 < med_sum < 1.1e6:
    raise SystemExit(f"Cell Model Passports rsem_tpm is not log2(TPM + 1): median profile sum of 2^x - 1 is {med_sum:.4g}")
rna = rna.sort_values(["model_id", "gene_symbol", "dataset_id", "data_source", "duplicate", "rsem_tpm"])
rna.to_csv(OUT / "cmp_rna_sel.tsv", sep="\t", index=False)
log(f"   read {nrow} rows, kept {len(rna)} for {rna.model_id.nunique()} models")
json.dump(meta, open(OUT / "meta.json", "w"), indent=1, sort_keys=True)
# the same counts in results/, so that the figures stage reads nothing outside the repository
RES = Path(__file__).resolve().parent / "results"
RES.mkdir(exist_ok=True)
json.dump(meta, open(RES / "extract_meta.json", "w"), indent=1, sort_keys=True)
log("done")
