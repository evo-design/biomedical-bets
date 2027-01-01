#!/usr/bin/env python3
"""Extract the small tables this bet needs from the large public matrices (runs on SLURM via 01_compute.sbatch).

Outputs (to DATA/pelo-focad-msi/extract/):
  crispr_full.parquet     DepMap 24Q4 Chronos gene effect, all models x all genes (symbols as columns)
  depmap_cn_sel.tsv       DepMap 24Q4 gene-level relative copy number for FOCAD, MTAP, CDKN2A
  depmap_expr_sel.tsv     DepMap 24Q4 log2(TPM+1) for proliferation markers (MKI67, PCNA, MCM2, TOP2A)
  depmap_ttc37_polyT.tsv  TTC37 intron poly-T length per model (MSIsensor2 weighted mean repeat count, chr5:95507014)
  depmap_ski_dmg.tsv      Damaging-mutation calls for SKIC2, SKIC3 (TTC37), SKIC8 per model
  depmap_growth.tsv       CRISPR-inferred growth rate per model (mean over screens)
  ps2019_sel.tsv          Project Score 2019 scaled Bayes factors for the selected genes (rows = cell line names)
  ps2_sel.tsv             Project Score 2 combined fold changes for the selected genes, with model metadata
  org_sel.tsv             Sanger organoid fold changes for the selected genes, with model metadata
  cmp_wgs_cn_sel.tsv      Cell Model Passports WGS (PURPLE) copy number for FOCAD and MTAP
"""
import io
import os
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

DEP = PUBLIC / "data" / "depmap_24q4"
DL = DATA / "pelo-focad-msi" / "dl"
OUT = DATA / "pelo-focad-msi" / "extract"
os.makedirs(OUT, exist_ok=True)

SEL_GENES = ["PELO", "HBS1L", "WRN", "PRMT5", "WDR77", "MAT2A"]
CN_GENES = ["FOCAD", "MTAP", "CDKN2A"]
EXPR_GENES = ["MKI67", "PCNA", "MCM2", "TOP2A"]
TTC37_SITE = ("chr5", 95507014)  # intronic poly-T tract in TTC37 (reference 11 repeats), Borck et al. 2025


def log(*a):
    print(*a, flush=True)


def depmap_cols(path, genes=None):
    """Read a DepMap matrix CSV (rows = ModelID, columns 'SYMBOL (Entrez)'); keep the given symbols or all."""
    head = pd.read_csv(path, nrows=0).columns.tolist()
    sym = {c: c.split(" (")[0] for c in head[1:]}
    keep = [c for c in head[1:] if genes is None or sym[c] in genes]
    if genes is not None:
        missing = sorted(set(genes) - {sym[c] for c in keep})
        if missing:
            raise SystemExit(f"{path.name}: columns missing for {missing}")
    df = pd.read_csv(path, usecols=[head[0]] + keep, index_col=0)
    df.columns = [sym[c] for c in df.columns]
    df.index.name = "ModelID"
    if df.columns.duplicated().any():
        dups = sorted(set(df.columns[df.columns.duplicated()]))
        if genes is not None and set(dups) & set(genes):
            raise SystemExit(f"{path.name}: duplicated symbols {dups}")
        log(f"  {path.name}: dropping {len(dups)} duplicated symbols (none selected): {dups[:5]}")
        df = df.loc[:, ~df.columns.duplicated(keep=False)]
    return df.sort_index()


def sanger_matrix(zpath, member_key, genes):
    """Read a Sanger fitness-score matrix (5 header lines, then gene rows) for the given symbols."""
    z = zipfile.ZipFile(zpath)
    name = [n for n in z.namelist() if member_key in n]
    if len(name) != 1:
        raise SystemExit(f"{zpath.name}: expected one member with {member_key}, got {name}")
    with z.open(name[0]) as fh:
        f = io.TextIOWrapper(fh, encoding="utf-8")
        head = [f.readline().rstrip("\n").split("\t") for _ in range(5)]
        rows = []
        for line in f:
            p = line.rstrip("\n").split("\t")
            if p[1] in genes:
                rows.append(p)
    if [h[0] for h in head[:4]] != ["model_name", "model_id", "source", "qc_pass"]:
        raise SystemExit(f"{zpath.name}: unexpected header {[h[0] for h in head]}")
    meta = pd.DataFrame({"model_name": head[0][3:], "model_id": head[1][3:], "source": head[2][3:],
                         "qc_pass": head[3][3:]})
    got = [r[1] for r in rows]
    missing = sorted(set(genes) - set(got))
    if missing:
        raise SystemExit(f"{zpath.name}: genes missing {missing}")
    vals = pd.DataFrame({r[1]: [float(v) if v not in ("", "NA") else np.nan for v in r[3:]] for r in rows})
    out = pd.concat([meta, vals[sorted(vals.columns)]], axis=1)
    out.insert(0, "column", range(len(out)))
    return out


log("DepMap CRISPR (full matrix)")
crispr = depmap_cols(DEP / "CRISPRGeneEffect.csv")
crispr.to_parquet(OUT / "crispr_full.parquet")
log("  ", crispr.shape)

log("DepMap copy number")
cn = depmap_cols(DEP / "OmicsCNGene.csv", CN_GENES)
cn.to_csv(OUT / "depmap_cn_sel.tsv", sep="\t")
log("  ", cn.shape)

log("DepMap expression")
expr = depmap_cols(DEP / "OmicsExpressionProteinCodingGenesTPMLogp1.csv", EXPR_GENES)
expr.to_csv(OUT / "depmap_expr_sel.tsv", sep="\t")
log("  ", expr.shape)

log("DepMap TTC37 intron poly-T (OmicsMicrosatelliteRepeatsProfile)")
ms = pd.read_csv(DL / "depmap_24q4" / "OmicsMicrosatelliteRepeatsProfile.csv", low_memory=False)
row = ms[(ms["Chromosome"] == TTC37_SITE[0]) & (ms["Location"] == TTC37_SITE[1])]
if len(row) != 1:
    raise SystemExit(f"expected one TTC37 site row, got {len(row)}")
log("   site:", row.iloc[0, :5].tolist())
prof = pd.read_csv(DL / "depmap_24q4" / "OmicsDefaultModelProfiles.csv")
pr2m = prof[prof["ProfileType"] == "dna"].set_index("ProfileID")["ModelID"]
v = row.iloc[0, 5:]
v.index = [pr2m.get(i) for i in v.index]
v = pd.to_numeric(v[pd.notna(v.index)], errors="coerce")
ttc = v.groupby(level=0).mean().rename("TTC37_polyT")
ttc.index.name = "ModelID"
ttc.sort_index().to_csv(OUT / "depmap_ttc37_polyT.tsv", sep="\t")
log(f"   {int(ttc.notna().sum())} models with a value")

log("DepMap damaging mutations in SKI genes")
dmg = depmap_cols(DL / "depmap_24q4" / "OmicsSomaticMutationsMatrixDamaging.csv", ["SKIC2", "SKIC3", "SKIC8"])
dmg.to_csv(OUT / "depmap_ski_dmg.tsv", sep="\t")
log("  ", dmg.shape)

log("DepMap growth rate")
gr = pd.read_csv(DL / "depmap_24q4" / "CRISPRInferredModelGrowthRate.csv", index_col=0)
gr = gr.apply(pd.to_numeric, errors="coerce").mean(axis=1).rename("growth")
gr.index.name = "ModelID"
gr.sort_index().to_csv(OUT / "depmap_growth.tsv", sep="\t")

log("Project Score 2019 scaled Bayes factors")
with zipfile.ZipFile(DL / "projectscore" / "essentiality_matrices.zip") as z:
    with z.open("EssentialityMatrices/03_scaledBayesianFactors.tsv") as fh:
        ps = pd.read_csv(fh, sep="\t", index_col=0)
missing = sorted(set(SEL_GENES) - set(ps.index))
if missing:
    raise SystemExit(f"Project Score 2019: genes missing {missing}")
ps = ps.loc[SEL_GENES].T
ps.index.name = "cell_line"
ps.to_csv(OUT / "ps2019_sel.tsv", sep="\t")
log("  ", ps.shape)

log("Project Score 2 combined fold changes")
ps2 = sanger_matrix(DL / "cmp" / "Project_Score2_fitness_scores_Sanger_v2_Broad_21Q2_20250624.zip",
                    "fold_change_values", SEL_GENES)
ps2.to_csv(OUT / "ps2_sel.tsv", sep="\t", index=False)
log("  ", ps2.shape)

log("Sanger organoid fold changes")
org = sanger_matrix(DL / "cmp" / "Organoids_fitness_scores_20260723.zip", "fold_change_values", SEL_GENES)
org.to_csv(OUT / "org_sel.tsv", sep="\t", index=False)
log("  ", org.shape)

log("Cell Model Passports WGS copy number")
w = pd.read_csv(DL / "cmp" / "WGS_purple_CNV_genes_latest.csv.gz",
                usecols=["model_id", "symbol", "total_copy_number", "cn_category"])
w = w[w.symbol.isin(["FOCAD", "MTAP"])]
if w.empty:
    raise SystemExit("no WGS copy-number rows for FOCAD/MTAP")
w = w.sort_values(["model_id", "symbol", "total_copy_number", "cn_category"])
w.to_csv(OUT / "cmp_wgs_cn_sel.tsv", sep="\t", index=False)
log(f"   {w.model_id.nunique()} models")
log("done")
