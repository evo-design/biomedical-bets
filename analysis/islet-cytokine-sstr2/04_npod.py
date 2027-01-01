"""nPOD laser-captured islets (GSE284772): insulin-positive islets with and without CD3+ infiltrate, within donor.

    python 04_npod.py

The series matrix holds one value per islet and transcript cluster (Affymetrix HTA 2.0); values above 100 are taken as
linear and log2-transformed. A gene's value is the mean over its transcript clusters (GPL17586 gene assignment). For
each donor with both kinds of insulin-positive islets (histological phenotype INS+CD3+ and INS+CD3-), the change is the
mean of the infiltrated islets minus the mean of the others. Writes results/npod_within_donor.tsv (summary) and
results/npod_donor_changes.tsv (one row per gene and donor).
"""
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
R.mkdir(exist_ok=True)
D = DATA / "islet-cytokine-sstr2" / "dl" / "geo"
GENES = ["SSTR2", "GPR119", "GCG", "INS", "SST", "STAT1", "CXCL10", "GBP1", "PTPRC"]

meta = {}
with gzip.open(D / "GSE284772_series_matrix.txt.gz", "rt") as f:
    for line in f:
        if line.startswith("!series_matrix_table_begin"):
            break
        parts = [x.strip('"') for x in line.rstrip("\n").split("\t")]
        if parts[0] == "!Sample_title":
            meta["title"] = parts[1:]
        elif parts[0] == "!Sample_geo_accession":
            meta["gsm"] = parts[1:]
        elif parts[0] == "!Sample_characteristics_ch1":
            k = parts[1].split(":")[0]
            meta[k] = [x.split(": ", 1)[1] if ": " in x else x for x in parts[1:]]
    X = pd.read_csv(f, sep="\t", index_col=0, comment="!")
md = pd.DataFrame(meta)
md["donor"] = md.title.str.split(" ").str[0]
md["group"] = md.title.str.split("_").str[0]   # ND, sAAb, mAAb, or T1D
md = md.set_index("gsm")
print("islets", len(md), "matrix", X.shape)
if np.nanmax(X.values) > 100:
    X = np.log2(X.clip(lower=1))
gpl = pd.read_csv(D / "GPL17586_platform_table.tsv.gz", sep="\t", comment="#", dtype=str, low_memory=False).set_index("ID")


def sym(s):
    if not isinstance(s, str) or s == "---":
        return None
    p = s.split(" // ")
    return p[1].strip() if len(p) > 1 else None


gpl["sym"] = gpl["gene_assignment"].map(sym)
E = {}
for g in GENES:
    ids = [i for i in gpl.index[gpl.sym == g] if i in X.index]
    if not ids:
        raise SystemExit(f"{g}: no transcript cluster on the array")
    E[g] = X.loc[ids].mean(axis=0)
E = pd.DataFrame(E).loc[md.index]
ph = md["histological_phenotype"]
rows, drows = [], []
for g in GENES:
    diffs = []
    for k, (d, x) in enumerate(md[ph.str.startswith("INS+")].groupby("donor")):
        a = E.loc[x.index[ph[x.index] == "INS+CD3+"], g]
        b = E.loc[x.index[ph[x.index] == "INS+CD3-"], g]
        if len(a) and len(b):
            diffs.append(a.mean() - b.mean())
            drows.append(dict(gene=g, donor=d, group=x.group.iloc[0], islets_infiltrated=len(a), islets_other=len(b), change=diffs[-1]))
    diffs = np.array(diffs)
    rows.append(dict(gene=g, donors=len(diffs), median_change=round(float(np.median(diffs)), 4),
                     higher_in_infiltrated=int((diffs > 0).sum()), wilcoxon_p=float(f"{wilcoxon(diffs).pvalue:.3g}")))
r = pd.DataFrame(rows)
r.to_csv(R / "npod_within_donor.tsv", sep="\t", index=False)
pd.DataFrame(drows).round(4).to_csv(R / "npod_donor_changes.tsv", sep="\t", index=False)
print(r.to_string(index=False))
