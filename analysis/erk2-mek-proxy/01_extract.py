#!/usr/bin/env python3
"""Step 01: build the per-line table and the genome-wide CRISPR matrix used by every later step.

Reads the raw public files (DepMap 24Q4, GDSC1 and GDSC2 release 8.5, DEMETER2 v6, Sanger Project Score 2019, the
Tahoe-100M cell-line list) and writes to DATA/erk2-mek-proxy/extract/:
  lines.tsv            one row per eligible DepMap model: donor, lineage, Sanger ID, Tahoe flag, CRISPR libraries
                       behind the Chronos score, covariates (10-gene
                       MAPK pathway activity score, 16-gene proliferation RNA, MAPK1 and MAPK3 RNA, KRAS/NRAS/HRAS/BRAF
                       hotspot calls), sign-reversed Chronos effects of the pathway genes, sign-reversed DEMETER2 and
                       Project Score effects of MAPK1 and MAPK3, and the GDSC1 and GDSC2 outcomes
  crispr_scan.parquet  sign-reversed Chronos gene effect (all genes) for eligible models
  extract_summary.json counts used in the text (also copied to analysis/erk2-mek-proxy/results/ for step 03)

Eligible models: not engineered; lineage not Normal or Fibroblast; donor (PatientID) and lineage
annotated; Sanger IDs shared by two DepMap models are dropped. Sign reversal: higher = more dependent.
Outcomes, per GDSC screen: AUC is pivoted by drug name (median over duplicate compound IDs); sensitivity is -AUC; each
drug is converted to a percentile rank over all screened lines. The MEK-panel outcome is the mean percentile over
trametinib, refametinib, selumetinib and PD0325901 (at least two drugs); the background is the mean percentile over all
other drugs; the raw outcome for prediction is the mean -AUC over the complete four-drug panel. Two further raw panels
are controls: three direct ERK inhibitors and three cytotoxic drugs.
"""
import io
import json
import re
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

DM = PUBLIC / "data" / "depmap_24q4"
DL = DATA / "erk2-mek-proxy" / "dl"
OUT = DATA / "erk2-mek-proxy" / "extract"
OUT.mkdir(parents=True, exist_ok=True)

MEKD = ["Trametinib", "Refametinib", "Selumetinib", "PD0325901"]
ERKD = ["SCH772984", "Ulixertinib", "VX-11e"]            # direct ERK inhibitors (control panel)
CYTO = ["Paclitaxel", "Gemcitabine", "Epirubicin"]       # cytotoxic drugs (control panel)
MPAS = "PHLDA1 SPRY2 SPRY4 DUSP4 DUSP6 CCND1 EPHA2 EPHA4 ETV4 ETV5".split()   # Wagle et al. 2018
CYC = "MKI67 PCNA MCM2 MCM3 MCM4 MCM5 MCM6 MCM7 CDC6 TK1 TOP2A CCNA2 CCNB1 CDK1 UBE2C RRM2".split()
DEPS = ["MAPK1", "MAPK3", "KRAS", "BRAF", "MAP2K1", "MAP2K2", "SHOC2", "RAF1"]
HOT = ["KRAS", "NRAS", "HRAS", "BRAF"]
summary = {}


def sym(c):
    return re.sub(r" \(\d+\)$", "", str(c))


def read_matrix(path, keep=None):
    """DepMap model x gene CSV; columns renamed to symbols. keep: a set of symbols to select columns."""
    head = pd.read_csv(path, nrows=0).columns
    if keep is None:
        x = pd.read_csv(path, index_col=0)
    else:
        use = [0] + [i for i, c in enumerate(head) if i > 0 and sym(c) in keep]
        x = pd.read_csv(path, index_col=0, usecols=use)
    x.columns = [sym(c) for c in x.columns]
    if x.columns.duplicated().any():
        dup = sorted(set(x.columns[x.columns.duplicated()]))
        print(f"warning: {path.name}: {len(dup)} duplicated symbols, first kept: {dup[:5]}", flush=True)
        x = x.loc[:, ~x.columns.duplicated()]
    x.index = x.index.astype(str)
    return x


# ---------------------------------------------------------------- models
m = pd.read_csv(DM / "Model.csv", low_memory=False).set_index("ModelID")
m.index = m.index.astype(str)
z = m[["PatientID", "OncotreeLineage", "SangerModelID", "EngineeredModel", "RRID", "CCLEName",
       "StrippedCellLineName"]].copy()
eng = z.EngineeredModel.fillna("").astype(str).str.lower()  # pandas 3 keeps missing values as NaN
z = z[eng.isin(["nan", "false", "no", "none", ""])]
z = z[~z.OncotreeLineage.isin(["Normal", "Fibroblast"])].dropna(subset=["PatientID", "OncotreeLineage"])
sanger = m.SangerModelID.dropna()
dup_sanger = set(sanger[sanger.duplicated(keep=False)])
z.loc[z.SangerModelID.isin(dup_sanger), "SangerModelID"] = np.nan
summary["n_models_all"] = int(len(m))
summary["n_models_eligible"] = int(len(z))
summary["n_sanger_ids_shared"] = len(dup_sanger)

# Tahoe-100M lines (discovery set, excluded from the tests): Cellosaurus accessions -> DepMap donors
ctx = re.findall(r"^\s+(CVCL_[0-9A-Z]+):", (DL / "tahoe" / "contexts.yaml").read_text(), flags=re.M)
tahoe_models = m[m.RRID.isin(set(ctx))]
tahoe_pat = set(tahoe_models.PatientID.dropna())
z["tahoe"] = z.PatientID.isin(tahoe_pat)
summary["n_tahoe_cellosaurus"] = len(set(ctx))
summary["n_tahoe_cellosaurus_mapped"] = int(tahoe_models.RRID.nunique())
summary["n_tahoe_donors"] = len(tahoe_pat)
summary["n_eligible_models_tahoe"] = int(z.tahoe.sum())
print("Tahoe accessions", len(set(ctx)), "mapped", tahoe_models.RRID.nunique(), "donors", len(tahoe_pat), flush=True)

# ---------------------------------------------------------------- DepMap omics and CRISPR
ex = read_matrix(DM / "OmicsExpressionProteinCodingGenesTPMLogp1.csv", keep=set(MPAS + CYC + ["MAPK1", "MAPK3"]))
missing = sorted(set(MPAS + CYC + ["MAPK1", "MAPK3"]) - set(ex.columns))
if missing:
    raise SystemExit(f"expression genes missing: {missing}")
hot = read_matrix(DL / "depmap_24q4" / "OmicsSomaticMutationsMatrixHotspot.csv", keep=set(HOT))
ge = read_matrix(DM / "CRISPRGeneEffect.csv")
print("expression", ex.shape, "hotspots", hot.shape, "gene effect", ge.shape, flush=True)
summary["n_crispr_models"] = int(ge.shape[0])
summary["n_crispr_genes"] = int(ge.shape[1])

zx = (ex[MPAS] - ex[MPAS].mean()) / ex[MPAS].std()
z["MPAS"] = (zx.sum(axis=1, min_count=10) / np.sqrt(10)).reindex(z.index)
z["prolif"] = ex[CYC].mean(axis=1).reindex(z.index)
z["RNA_MAPK1"] = ex["MAPK1"].reindex(z.index)
z["RNA_MAPK3"] = ex["MAPK3"].reindex(z.index)
for g in HOT:
    z["mut_" + g] = hot[g].reindex(z.index)
for g in DEPS:
    z["dep_" + g] = -ge[g].reindex(z.index)

# CRISPR libraries behind each model's Chronos score (screen IDs end in AV = Broad Avana, KY = Sanger KY, CD = other)
smap = pd.read_csv(DL / "depmap_24q4" / "CRISPRScreenMap.csv")
smap["lib"] = smap.ScreenID.astype(str).str.split(".").str[1].str[:2]
libs = smap.groupby("ModelID")["lib"].agg(lambda x: "+".join(sorted(set(x))))
libs.index = libs.index.astype(str)
z["crispr_libraries"] = libs.reindex(z.index)

# ---------------------------------------------------------------- DEMETER2 combined RNAi (CCLE names -> ModelID)
d2 = pd.read_csv(DL / "demeter2" / "D2_combined_gene_dep_scores.csv", index_col=0)
d2 = d2.loc[[i for i in d2.index if str(i).split(" ")[0] in ("MAPK1", "MAPK3")]]
d2.index = [str(i).split(" ")[0] for i in d2.index]
d2 = d2.T
summary["n_rnai_lines"] = int(len(d2))
ccle2id = (m.reset_index().dropna(subset=["CCLEName"]).drop_duplicates("CCLEName", keep=False)
           .set_index("CCLEName").ModelID)
d2["ModelID"] = d2.index.map(ccle2id)
summary["n_rnai_lines_mapped"] = int(d2.ModelID.notna().sum())
d2 = d2.dropna(subset=["ModelID"]).set_index("ModelID")
d2 = d2[~d2.index.duplicated(keep=False)]
z["rnai_MAPK1"] = -d2["MAPK1"].reindex(z.index)
z["rnai_MAPK3"] = -d2["MAPK3"].reindex(z.index)

# ---------------------------------------------------------------- Sanger Project Score (cell-line names -> ModelID)
with zipfile.ZipFile(DL / "projectscore" / "essentiality_matrices.zip") as zf:
    raw = zf.read("EssentialityMatrices/01_corrected_logFCs.tsv")
ps = pd.read_csv(io.BytesIO(raw), sep="\t", index_col=0)
summary["n_projectscore_samples"] = int(ps.shape[1])
ps = ps.loc[["MAPK1", "MAPK3"]].T


def norm(x):
    return re.sub("[^A-Z0-9]", "", str(x).upper())


mm = m.reset_index()
mm["norm"] = mm.StrippedCellLineName.map(norm)
mm = mm[~mm.norm.duplicated(keep=False)].set_index("norm").ModelID
ps["ModelID"] = [mm.get(norm(c)) for c in ps.index]
summary["n_projectscore_mapped"] = int(ps.ModelID.notna().sum())
ps = ps.dropna(subset=["ModelID"])
ps = ps[~ps.ModelID.duplicated(keep=False)].set_index("ModelID")
z["ps_MAPK1"] = -ps["MAPK1"].reindex(z.index)
z["ps_MAPK3"] = -ps["MAPK3"].reindex(z.index)

# ---------------------------------------------------------------- GDSC outcomes
for k in (2, 1):
    g = pd.read_excel(DL / "gdsc" / f"GDSC{k}_fitted_dose_response_27Oct23.xlsx",
                      usecols=["DRUG_ID", "DRUG_NAME", "SANGER_MODEL_ID", "AUC"])
    summary[f"gdsc{k}_rows"] = int(len(g))
    summary[f"gdsc{k}_drugs"] = int(g.DRUG_NAME.nunique())
    summary[f"gdsc{k}_lines"] = int(g.SANGER_MODEL_ID.nunique())
    a = g.pivot_table(index="SANGER_MODEL_ID", columns="DRUG_NAME", values="AUC", aggfunc="median")
    for d in MEKD:
        if d not in a.columns:
            raise SystemExit(f"GDSC{k}: {d} missing")
        print(f"GDSC{k}", d, "IDs", sorted(g[g.DRUG_NAME == d].DRUG_ID.unique().tolist()), flush=True)
    sens = -a
    pct = sens.rank(pct=True)
    y = z[["SangerModelID"]].join(pct, on="SangerModelID")
    yraw = z[["SangerModelID"]].join(sens, on="SangerModelID")
    others = [c for c in a.columns if c not in MEKD]
    z[f"y{k}"] = y[MEKD].mean(axis=1).where(y[MEKD].notna().sum(axis=1) >= 2)
    z[f"bg{k}"] = y[others].mean(axis=1)
    z[f"raw{k}"] = yraw[MEKD].mean(axis=1).where(yraw[MEKD].notna().all(axis=1))
    if k == 2:
        for name, panel in (("erk", ERKD), ("cyto", CYTO)):
            miss = [d for d in panel if d not in a.columns]
            if miss:
                raise SystemExit(f"GDSC2: {miss} missing")
            z[f"raw2_{name}"] = yraw[panel].mean(axis=1).where(yraw[panel].notna().all(axis=1))

z = z.drop(columns=["EngineeredModel"]).sort_index()
z.index.name = "ModelID"
z.to_csv(OUT / "lines.tsv", sep="\t")
scan = ge.reindex(z.index.intersection(ge.index)).sort_index()
(-scan).astype("float64").to_parquet(OUT / "crispr_scan.parquet")
summary["n_eligible_with_crispr"] = int(len(scan))
(OUT / "extract_summary.json").write_text(json.dumps(summary, indent=1, sort_keys=True) + "\n")
RES = Path(__file__).resolve().parent / "results"
RES.mkdir(exist_ok=True)
(RES / "extract_summary.json").write_text(json.dumps(summary, indent=1, sort_keys=True) + "\n")
print(json.dumps(summary, indent=1, sort_keys=True))
