#!/usr/bin/env python3
"""Step 01: parse the public inputs into compact tables for step 02.

Reads (see fetch_data.sh) DepMap 24Q4 models, Chronos gene effects and expression; DepMap 26Q1 Chronos; DEMETER2 RNAi;
the Chapeau et al. 2024 source data for Fig. 1i (IAG933 GI50 and Amax in 283 cell lines); the YAP/TAZ signature genes
of Kanai et al. 2024 (Table S1) and of Cordenonsi et al. 2011 (MSigDB M2871); and TCGA PanCanAtlas expression of a few
genes with ABSOLUTE purity. Writes to DATA/itga3-tead-marker/extract/:

  models.tsv          DepMap 24Q4 model annotation with flags for CRISPR and RNA data and the donor split (below)
  expr.parquet        log2(TPM + 1), protein-coding genes, all models with RNA (float32, gene symbols as columns)
  crispr.parquet      Chronos gene effect, all screened models (float32)
  d2.parquet          DEMETER2 combined RNAi scores for selected genes, mapped to DepMap model IDs
  g26.parquet         DepMap 26Q1 Chronos for selected genes
  iag933.tsv          the Fig. 1i source data with a normalised name key
  signatures.json     gene lists of the signatures used as covariates
  tcga.tsv            TCGA primary tumours: cancer type, ABSOLUTE purity, ITGA3 and the four score genes

Donor split (rebuilt from public data; it reproduces the split of an earlier exploratory scan of DepMap in which the
ITGA3-TEAD1 pair was first noticed). One unengineered model per patient among models with both Chronos and RNA data,
fibroblast lines excluded, lineages with at least 9 such donors kept; within each lineage a third of donors
(round(n * 0.33)) is drawn without replacement as "holdout" with numpy default_rng(9013), lineages taken in sorted
order and models in sorted ModelID order. The rest is "discovery".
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

SLUG = "itga3-tead-marker"
DM = PUBLIC / "data" / "depmap_24q4"
DL = DATA / SLUG / "dl"
OUT = DATA / SLUG / "extract"
OUT.mkdir(parents=True, exist_ok=True)

SEL_DEP = ["TEAD1", "TEAD2", "TEAD3", "TEAD4", "YAP1", "WWTR1", "ITGA3", "ITGB1"]
FOUR = ["CCN1", "CCN2", "ANKRD1", "AMOTL2"]


def sym(c):
    return re.sub(r" \(\d+\)$", "", str(c))


def read_matrix(path, keep=None):
    """Model x gene CSV with 'SYMBOL (entrez)' headers; columns renamed to symbols, first of duplicates kept."""
    head = pd.read_csv(path, nrows=0).columns
    if keep is None:
        x = pd.read_csv(path, index_col=0, dtype={c: "float32" for c in head[1:]})
    else:
        use = [0] + [i for i, c in enumerate(head) if i > 0 and sym(c) in keep]
        x = pd.read_csv(path, index_col=0, usecols=use)
    x.columns = [sym(c) for c in x.columns]
    if x.columns.duplicated().any():
        dup = sorted(set(x.columns[x.columns.duplicated()]))
        print(f"warning: {path.name}: {len(dup)} duplicated symbols, first kept: {dup[:5]}", flush=True)
        x = x.loc[:, ~x.columns.duplicated()]
    x.index = pd.Index([str(i) for i in x.index], dtype=object)
    x.columns = pd.Index([str(c) for c in x.columns], dtype=object)
    return x


# ------------------------------------------------------------------ DepMap 24Q4
mt = pd.read_csv(DM / "Model.csv", low_memory=False)
mt.index = pd.Index([str(i) for i in mt.ModelID], dtype=object)
ge = read_matrix(DM / "CRISPRGeneEffect.csv")
ex = read_matrix(DM / "OmicsExpressionProteinCodingGenesTPMLogp1.csv")
print("Chronos", ge.shape, "expression", ex.shape, flush=True)
for g in SEL_DEP:
    if g not in ge.columns:
        raise KeyError(f"{g} missing from Chronos")
for g in FOUR + ["ITGA3"]:
    if g not in ex.columns:
        raise KeyError(f"{g} missing from expression")

# donor split
m = mt.loc[[i for i in ge.index if i in set(ex.index) and i in mt.index]].copy()
m = m.dropna(subset=["OncotreeLineage", "PatientID"])
m = m[(~m.OncotreeLineage.isin(["Fibroblast", "Non-Cancerous"])) & m.EngineeredModel.isna()]
m = m.sort_index().drop_duplicates("PatientID")
m = m[m.groupby("OncotreeLineage").PatientID.transform("size") >= 9].copy()
rng = np.random.default_rng(9013)
m["group"] = "discovery"
for _, t in m.groupby("OncotreeLineage"):
    m.loc[rng.choice(t.index, size=round(len(t) * .33), replace=False), "group"] = "holdout"
print("split donors", len(m), m.group.value_counts().to_dict(), flush=True)

cols = ["ModelID", "PatientID", "CellLineName", "StrippedCellLineName", "CCLEName", "OncotreeLineage",
        "OncotreePrimaryDisease", "EngineeredModel", "GrowthPattern"]
models = mt[cols].copy()
models["in_crispr"] = models.index.isin(ge.index).astype(int)
models["in_expr"] = models.index.isin(ex.index).astype(int)
models["group"] = models.index.map(m.group).fillna("")
models.sort_index().to_csv(OUT / "models.tsv", sep="\t", index=False)

ex.sort_index().to_parquet(OUT / "expr.parquet")
ge.sort_index().to_parquet(OUT / "crispr.parquet")

# ------------------------------------------------------------------ DepMap 26Q1 Chronos (selected genes)
g26 = read_matrix(DL / "depmap_26q1" / "CRISPRGeneEffect_26Q1.csv", keep=set(SEL_DEP))
g26.sort_index().to_parquet(OUT / "g26.parquet")
print("26Q1 Chronos", g26.shape, flush=True)

# ------------------------------------------------------------------ DEMETER2 (genes x CCLE names)
d2 = pd.read_csv(DL / "demeter2" / "D2_combined_gene_dep_scores.csv", index_col=0)
d2.index = [sym(i) for i in d2.index]
d2 = d2.loc[[g for g in SEL_DEP if g in d2.index]]
d2 = d2.loc[~d2.index.duplicated()].T
name2id = {n: i for i, n in mt.set_index("ModelID")["CCLEName"].dropna().items()}
n_cols = len(d2)
d2.index = [name2id.get(c) for c in d2.index]
d2 = d2.loc[[i is not None for i in d2.index]].groupby(level=0).mean()
d2.index = pd.Index([str(i) for i in d2.index], dtype=object)
d2.columns = pd.Index([str(c) for c in d2.columns], dtype=object)
print(f"DEMETER2: {n_cols} screened lines, {len(d2)} mapped to DepMap models; genes {list(d2.columns)}", flush=True)
d2.sort_index().to_parquet(OUT / "d2.parquet")

# ------------------------------------------------------------------ Chapeau et al. 2024 source data, Fig. 1i
src = DL / "chapeau" / "43018_2024_754_MOESM2_ESM.xlsx"
raw = pd.read_excel(src, sheet_name="Fig 1i", header=1, usecols="A:H")
raw.columns = ["name", "Amax", "GI50", "CYR61", "CTGF", "ANKRD1", "AMOTL2", "four_pub"]
raw = raw.dropna(subset=["name"])
raw["name"] = raw["name"].astype(str)
raw["key"] = raw["name"].str.upper().str.replace(r"[^A-Z0-9]", "", regex=True)
raw = raw.astype({"Amax": float, "GI50": float, "CYR61": float, "CTGF": float, "ANKRD1": float, "AMOTL2": float,
                  "four_pub": float})
print("Fig 1i rows", len(raw), "GI50 max", raw.GI50.max(), flush=True)
raw.to_csv(OUT / "iag933.tsv", sep="\t", index=False)

# ------------------------------------------------------------------ signatures
with zipfile.ZipFile(DL / "kanai" / "cancers-16-00852-s001.zip") as z:
    t1 = pd.read_excel(io.BytesIO(z.read("Table S1.xlsx")), sheet_name="Tab 4 Gene Signatures", header=None)
if str(t1.iloc[0, 12]).strip() != "YAP/TAZ Up" or str(t1.iloc[0, 13]).strip() != "YAP/TAZ Down":
    raise ValueError("Kanai Table S1 layout changed")
alias = {"CYR61": "CCN1", "CTGF": "CCN2"}
kanai_up = [alias.get(g, g) for g in t1.iloc[3:, 12].dropna().astype(str).str.strip()]
kanai_down = [alias.get(g, g) for g in t1.iloc[3:, 13].dropna().astype(str).str.strip()]
cord = json.loads((DL / "msigdb" / "CORDENONSI_YAP_CONSERVED_SIGNATURE.json").read_text())
cord = cord["CORDENONSI_YAP_CONSERVED_SIGNATURE"]["geneSymbols"]
sigs = {"kanai_up": kanai_up, "kanai_down": kanai_down, "cordenonsi": cord, "four": FOUR}
for k, v in sigs.items():
    present = [g for g in v if g in ex.columns]
    print(f"signature {k}: {len(v)} genes, {len(present)} in DepMap expression; ITGA3 in set: {'ITGA3' in v}",
          flush=True)
(OUT / "signatures.json").write_text(json.dumps(sigs, indent=1) + "\n")

# ------------------------------------------------------------------ TCGA PanCanAtlas: ITGA3, four genes, purity
# Same rules as the companion analysis of the four-gene score in tumour tissue: primary tumours (sample type 01),
# expression clipped at 0 and log2(1 + x), aliquots of one sample averaged, cancer type from the aliquot annotation
# (FFPE pilot aliquots dropped), ABSOLUTE purity from samples with call status "called".
ENTREZ = {"CYR61|3491": "CCN1", "CTGF|1490": "CCN2", "ANKRD1|27063": "ANKRD1", "AMOTL2|51421": "AMOTL2",
          "ITGA3|3675": "ITGA3"}
tc = DL / "tcga"
rows = {}
with open(tc / "EBPlusPlusAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.tsv") as fh:
    header = [h.strip('"') for h in fh.readline().rstrip("\n").split("\t")]
    for line in fh:
        key = line[:line.index("\t")].strip('"')
        if key in ENTREZ:
            rows[ENTREZ[key]] = pd.to_numeric(pd.Series(line.rstrip("\n").split("\t")[1:]), errors="coerce").values
if set(ENTREZ.values()) - set(rows):
    raise KeyError(f"genes not found in EB++: {sorted(set(ENTREZ.values()) - set(rows))}")
te = pd.DataFrame(rows, index=header[1:])
te = np.log2(1 + te.clip(lower=0))
qa = pd.read_csv(tc / "merged_sample_quality_annotations.tsv", sep="\t",
                 usecols=["aliquot_barcode", "cancer type", "platform"])
qa = qa[qa.platform.str.contains("RNASeqV2", na=False)][["aliquot_barcode", "cancer type"]].drop_duplicates()
if qa.aliquot_barcode.duplicated().any():
    raise ValueError("RNA-seq aliquots with more than one cancer type")
te["cancer_type"] = te.index.map(qa.set_index("aliquot_barcode")["cancer type"])
te["sample"] = [s[:15] for s in te.index]
te = te[te["sample"].str[13:15] == "01"]
te = te[te.cancer_type.notna() & (te.cancer_type != "FPPP")]
te = te.groupby(["sample", "cancer_type"]).mean().reset_index(level="cancer_type")
ab = pd.read_csv(tc / "TCGA_mastercalls.abs_tables_JSedit.fixed.txt", sep="\t")
ab = ab[ab["call status"] == "called"]
pur = ab.groupby(ab["array"].str[:15])["purity"].mean()
te["purity"] = te.index.map(pur)
te["four"] = te[FOUR].mean(axis=1)
te.sort_index().to_csv(OUT / "tcga.tsv", sep="\t", float_format="%.6f")
print("TCGA primary tumours", len(te), "with purity", int(te.purity.notna().sum()), flush=True)
print("01_extract: done", flush=True)

# ------------------------------------------------------------------ Sanger tumour organoid biobank (Herranz-Ors 2026)
# Supplementary tables: 2 (sample availability and DepMap overlap), 3 (RNA-seq TPM), 6 (CRISPR log fold changes).
ORG_GENES = sorted(set(FOUR) | {"ITGA3"} | set(kanai_up) | set(cord))
ORG_KO = ["TEAD1", "WWTR1", "YAP1"]
with zipfile.ZipFile(DL / "organoids" / "41586_2026_10830_MOESM3_ESM.zip") as z:
    av = pd.read_excel(io.BytesIO(z.read("supplementary_table_2_revision.xlsx")), sheet_name="data_availability")
    tpm = pd.read_excel(io.BytesIO(z.read("supplementary_table_3_revision.xlsx")), sheet_name="RNAseq_TPM")
    parts = []
    with z.open("supplementary_table_6_revision.csv") as fh:
        for ch in pd.read_csv(fh, sep=" ", usecols=["sample_ID", "gene", "library", "LFC"], chunksize=1_000_000):
            parts.append(ch[ch.gene.isin(ORG_KO)])
lfc = pd.concat(parts)
# A few organoids were screened with both CRISPR libraries; keep the screen with the library used for most organoids.
main_lib = lfc.library.value_counts().index[0]
n_two = int(lfc.groupby("sample_ID").library.nunique().gt(1).sum())
print(f"organoids screened with two libraries: {n_two}; kept the {main_lib} screen for them", flush=True)
lfc = lfc.assign(pref=(lfc.library != main_lib).astype(int)).sort_values(["sample_ID", "gene", "pref"])
lfc = lfc.drop_duplicates(["sample_ID", "gene"]).drop(columns="pref")
lib = lfc.groupby("sample_ID").library.first()
lfc = lfc.pivot(index="sample_ID", columns="gene", values="LFC").add_suffix("_lfc")
tpm = tpm.dropna(subset=["gene"])
tpm = tpm[~tpm.gene.duplicated(keep=False) & tpm.gene.isin(ORG_GENES)].drop(columns="ENSEMBL_ID").set_index("gene")
org_rna = np.log2(1 + tpm.T.astype(float))
org = av.set_index("sample_ID")[["individual_ID", "primary_tumour_type", "overlap_Broad_DepMap"]]
org = org.join(lib).join(lfc, how="inner").join(org_rna, how="inner")
org.index.name = "sample_ID"
print("organoids with RNA and CRISPR", len(org), "genes", org_rna.shape[1], flush=True)
org.sort_index().to_csv(OUT / "organoids.tsv", sep="\t", float_format="%.6f")
print("01_extract organoids: done", flush=True)
