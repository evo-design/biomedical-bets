"""Step 4. A second breast cohort without bulk RNA: FELINE trial baseline biopsies (single-nucleus RNA, GEO GSE211434).

Streams the dense gene-by-nucleus count matrix and keeps only the rows of the four score genes and ITGA3. Using the
deposited cell table (patient, day, cell type, nCount_RNA), counts are pooled per patient at day 0 over cancer-cell
nuclei (CellType "Cancer cells") and over all other nuclei, with nCount_RNA as the denominator of counts per million.
Patients with at least 30 nuclei of each kind are kept. The question is whether, in this cohort, the cancer-cell and
non-cancer scores move together across patients (they did not in the Wu tumours). There is no separate bulk RNA, so
the pooled all-nuclei score is reported only as a description.

Outputs (results/)
  feline_day0_patients.tsv    per patient: nuclei and four-gene scores of each pool and of all nuclei
  feline_summary.tsv          Spearman correlations across patients
"""
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "tead-score-stroma"
GEO = DATA / SLUG / "dl" / "geo"
RES = Path(__file__).resolve().parent / "results"
RES.mkdir(exist_ok=True)
FOUR = ["CCN1", "CCN2", "ANKRD1", "AMOTL2"]
ALIAS = {"CYR61": "CCN1", "CTGF": "CCN2", "CCN1": "CCN1", "CCN2": "CCN2", "ANKRD1": "ANKRD1", "AMOTL2": "AMOTL2",
         "ITGA3": "ITGA3"}
MIN_NUCLEI = 30

ct = pd.read_csv(GEO / "GSE211434_cell_types.txt.gz", sep="\t",
                 usecols=["CellID", "Patient", "Day", "CellType", "nCount_RNA"]).set_index("CellID")

rows = {}
with gzip.open(GEO / "GSE211434_counts.txt.gz", "rb") as fh:
    header = fh.readline().decode().rstrip("\n").split("\t")
    if header[:3] != ["Gene", "Gene.ID", "Gene.Symbol"]:
        raise ValueError(f"unexpected header {header[:3]}")
    cells = header[3:]
    for line in fh:
        # the symbol is the third field; split only the first three fields before deciding to parse the row
        a = line.find(b"\t")
        b = line.find(b"\t", a + 1)
        c = line.find(b"\t", b + 1)
        sym = line[b + 1:c].decode()
        if sym in ALIAS:
            name = ALIAS[sym]
            if name in rows:
                raise ValueError(f"{name} appears twice in the matrix")
            rows[name] = np.array(line[c + 1:].decode().rstrip("\n").split("\t"), dtype=np.int64)
missing = set(ALIAS.values()) - set(rows)
if missing:
    raise KeyError(f"genes not found: {sorted(missing)}")
X = pd.DataFrame(rows, index=cells)
print("nuclei in matrix", len(X), "annotated", int(X.index.isin(ct.index).sum()), flush=True)
X = X.join(ct, how="inner")
d0 = X[X.Day == 0].copy()
d0["cancer"] = d0.CellType.eq("Cancer cells")
genes = FOUR + ["ITGA3"]
agg = d0.groupby(["Patient", "cancer"])[genes + ["nCount_RNA"]].sum()
n = d0.groupby(["Patient", "cancer"]).size()
allp = d0.groupby("Patient")[genes + ["nCount_RNA"]].sum()


def sc(df):
    return np.log2(1 + 1e6 * df[FOUR].div(df.nCount_RNA, axis=0)).mean(axis=1)


can, oth = agg.xs(True, level="cancer"), agg.xs(False, level="cancer")
nc, no = n.xs(True, level="cancer"), n.xs(False, level="cancer")
P = sorted(p for p in set(nc.index) & set(no.index) if nc[p] >= MIN_NUCLEI and no[p] >= MIN_NUCLEI)
tab = pd.DataFrame({"n_cancer": nc.loc[P], "n_other": no.loc[P], "cancer_four": sc(can.loc[P]),
                    "other_four": sc(oth.loc[P]), "all_four": sc(allp.loc[P])})
tab.index.name = "patient"
tab.sort_index().to_csv(RES / "feline_day0_patients.tsv", sep="\t", float_format="%.6g")
summ = pd.DataFrame([
    ["n_patients_day0", d0.Patient.nunique()], ["n_patients", len(P)],
    ["rho_cancer_other", spearmanr(tab.cancer_four, tab.other_four).statistic],
    ["p_cancer_other", spearmanr(tab.cancer_four, tab.other_four).pvalue],
    ["rho_all_cancer", spearmanr(tab.all_four, tab.cancer_four).statistic],
    ["rho_all_other", spearmanr(tab.all_four, tab.other_four).statistic],
    ["share_ccn2_cancer", d0[d0.cancer & d0.Patient.isin(P)].CCN2.sum() / d0[d0.Patient.isin(P)].CCN2.sum()],
    ["share_total_cancer", d0[d0.cancer & d0.Patient.isin(P)].nCount_RNA.sum() / d0[d0.Patient.isin(P)].nCount_RNA.sum()],
], columns=["quantity", "value"])
summ.to_csv(RES / "feline_summary.tsv", sep="\t", index=False, float_format="%.6g")
print(summ.to_string())
