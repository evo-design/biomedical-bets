"""IGIP across IMR-90 senescence stages, in proteomes, in the 82-donor RNA, in GTEx, and in protein databases.

    python3 analysis/igip-fibroblast-arrest/02_support.py

Inputs (DATA/igip-fibroblast-arrest/dl, from fetch_data.sh):
  dasilvafernandes2026/  IMR-90 replicative senescence, Supplementary Data 1 (proteomes) and 2 (FPKM at 4 stages)
  tsitsipatis2022/       proteome of dermal fibroblasts from 82 donors (Table S2)
  GSE226189/             RNA-seq of the same 82 lines (gene counts; age and sex in the file names)
  gtex/                  GTEx v8 median TPM per tissue
  uniprot/, hpa/         UniProt entry A6NJ69 and the Human Protein Atlas entry ENSG00000182700 (JSON)

Writes results/imr90_stages.tsv, results/proteome_presence.tsv, results/donor_rna.tsv, results/gtex.tsv,
results/annotation.tsv.
"""
import gzip
import json
import re
import sys
import tarfile
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
from statsmodels.regression.linear_model import OLS
from statsmodels.tools.tools import add_constant

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / HERE.name / "dl"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
ENSG, UNIPROT, SYMBOLS = "ENSG00000182700", "A6NJ69", {"IGIP", "C5orf53"}
# any cell naming IGIP: symbol, former symbol, UniProt accession (with isoform suffix or inside a protein group),
# entry name, Ensembl ID, or the protein name, case-insensitive
PAT = re.compile(r"(?<![A-Z0-9])(IGIP|C5ORF53|A6NJ69|ENSG00000182700)(?![A-Z0-9])|IGA-INDUCING", re.I)


def sheet_rows(path, name):
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    rows = list(wb[name].iter_rows(values_only=True))
    wb.close()
    return rows


# ---------------------------------------------------------------- IMR-90 FPKM at four stages of replicative senescence
x2 = DL / "dasilvafernandes2026" / "41467_2026_77686_MOESM4_ESM.xlsx"
rows = sheet_rows(x2, "transcriptome_data")
tr = pd.DataFrame(rows[1:], columns=rows[0])
ig = tr[tr.Gene_ID == ENSG]
if len(ig) != 1:
    raise SystemExit(f"IMR-90 transcriptome: expected one IGIP row, found {len(ig)}")
ig = ig.iloc[0]
st = []
for s in (1, 2, 3, 4):
    reps = [float(ig[c]) for c in tr.columns if re.fullmatch(rf"T{s}_\d\.robustFPKM", str(c))]
    st.append(dict(stage=s, n=len(reps), mean_fpkm=float(np.mean(reps)),
                   mean_log2=float(np.mean(np.log2(np.array(reps) + 0.2)))))
st = pd.DataFrame(st)
st["log2_change_vs_stage1"] = st.mean_log2 - st.mean_log2.iloc[0]
st["published_log2fc_4v1"] = float(ig["log2.fold.change..MLE...group.Age4.vs.Age1"])
st["published_bh_p_4v1"] = float(ig["BH_adjusted_p_value_Age4_Age1"])
st.to_csv(RES / "imr90_stages.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- is IGIP protein in any of the fibroblast proteomes?
pres = []
for path, label in [(DL / "dasilvafernandes2026" / "41467_2026_77686_MOESM3_ESM.xlsx", "IMR-90 senescence proteome"),
                    (DL / "tsitsipatis2022" / "ACEL-21-e13609-s002.xlsx", "82-donor fibroblast proteome")]:
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    for name in wb.sheetnames:
        n_rows, hits = 0, 0
        for r in wb[name].iter_rows(values_only=True):
            n_rows += 1
            if any(PAT.search(str(v)) for v in r if v is not None):
                hits += 1
        pres.append(dict(dataset=label, sheet=name, rows=n_rows, igip_rows=hits))
    wb.close()
pres = pd.DataFrame(pres)
pres.to_csv(RES / "proteome_presence.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- 82-donor RNA (GSE226189): IGIP against age
cnt, meta = {}, []
with tarfile.open(DL / "GSE226189" / "GSE226189_RAW.tar") as tf:
    for mm in sorted(tf.getmembers(), key=lambda m: m.name):
        if "geneCOUNT" not in mm.name:
            continue
        parts = mm.name.split("_")
        code = next(p for p in parts if re.fullmatch(r"Gt\d+", p))
        t = pd.read_csv(gzip.GzipFile(fileobj=tf.extractfile(mm)), sep="\t", index_col=0)
        cnt[code] = t.iloc[:, 0]
        meta.append((code, int(next(p for p in parts if p.startswith("AGE"))[3:]),
                     next(p for p in parts if p in ("M", "F"))))
C = pd.DataFrame(cnt)
C.index = C.index.astype(str).str.split(".").str[0]
C = C[C.index.str.startswith("ENSG")].astype(float)
lib = C.sum()
m = pd.DataFrame(meta, columns=["code", "age", "sex"]).set_index("code")
m["IGIP_log2cpm"] = np.log2(C.loc[ENSG] / lib * 1e6 + 0.2)
m["IGIP_counts"] = C.loc[ENSG]
X = add_constant(pd.DataFrame({"age10": m.age / 10, "male": (m.sex == "M").astype(float)}))
fit = OLS(m.IGIP_log2cpm, X).fit(cov_type="HC3")
lo, hi = fit.conf_int().loc["age10"]
pd.DataFrame([dict(quantity="IGIP log2 CPM per decade (age + sex, HC3)", value=fit.params["age10"], lo=lo, hi=hi,
                   p=fit.pvalues["age10"], n=int(fit.nobs), age_min=int(m.age.min()), age_max=int(m.age.max()),
                   median_counts=float(m.IGIP_counts.median()), median_cpm=float((C.loc[ENSG] / lib * 1e6).median()))]
             ).to_csv(RES / "donor_rna.tsv", sep="\t", index=False, float_format="%.6g")
m.reset_index().to_csv(RES / "donor_rna_points.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- GTEx v8 median TPM
with gzip.open(DL / "gtex" / "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz", "rt") as fh:
    fh.readline(); fh.readline()
    g = pd.read_csv(fh, sep="\t", index_col=0)
g.index = g.index.str.split(".").str[0]
row = g.loc[ENSG].drop("Description").astype(float).sort_values(ascending=False)
pd.DataFrame([dict(tissue=t, median_tpm=v, rank=i + 1) for i, (t, v) in enumerate(row.items())]
             ).to_csv(RES / "gtex.tsv", sep="\t", index=False, float_format="%.6g")

# ---------------------------------------------------------------- UniProt and Human Protein Atlas
up = json.load(open(DL / "uniprot" / "A6NJ69.json"))
hpa = json.load(open(DL / "hpa" / "ENSG00000182700.json"))
func = [t["value"] for c in up.get("comments", []) if c["commentType"] == "FUNCTION" for t in c["texts"]]
func_ev = sorted({e["evidenceCode"] for c in up.get("comments", []) if c["commentType"] == "FUNCTION"
                  for t in c["texts"] for e in t.get("evidences", [])})
ann = [dict(source="UniProt", field="recommended name", value=up["proteinDescription"]["recommendedName"]["fullName"]["value"]),
       dict(source="UniProt", field="protein existence", value=up["proteinExistence"]),
       dict(source="UniProt", field="length (amino acids)", value=up["sequence"]["length"]),
       dict(source="UniProt", field="function", value="; ".join(func)),
       dict(source="UniProt", field="function evidence", value=",".join(func_ev)),
       dict(source="HPA", field="evidence", value=hpa.get("Evidence")),
       dict(source="HPA", field="RNA tissue specificity", value=hpa.get("RNA tissue specificity")),
       dict(source="HPA", field="RNA tissue specific nTPM", value=json.dumps(hpa.get("RNA tissue specific nTPM"))),
       dict(source="HPA", field="secretome location", value=hpa.get("Secretome location"))]
pd.DataFrame(ann).to_csv(RES / "annotation.tsv", sep="\t", index=False)

pd.set_option("display.width", 200)
for f in ["imr90_stages", "proteome_presence", "donor_rna", "annotation"]:
    print(f"== {f}")
    print(pd.read_csv(RES / f"{f}.tsv", sep="\t").to_string())
print("== gtex (top 5 and fibroblasts)")
gt = pd.read_csv(RES / "gtex.tsv", sep="\t")
print(gt.head(5).to_string())
print(gt[gt.tissue.str.contains("fibroblast|Skin")].to_string())
