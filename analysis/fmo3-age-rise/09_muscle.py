"""FMO3 and age in skeletal muscle biopsies of living donors (GSE167186).

    python3 analysis/fmo3-age-rise/09_muscle.py

Bulk RNA-seq counts of vastus lateralis biopsies; donor age and group come from the series matrix of the bulk platform
(GPL20301), matched to count-matrix columns by exact sample title. Donors classed as sarcopenic are excluded (the
healthy subset). log2(1 + CPM) of FMO3, FMO2, and EDA2R (a gene known to rise with age in many tissues, the positive
control) against age, Spearman correlation, and the per-decade least-squares slope for FMO3.

Writes results/muscle_gse167186.tsv (per-gene tests) and results/muscle_donors.tsv (age and values; no sample IDs).
"""
import gzip
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
R.mkdir(exist_ok=True)
G = DATA / "fmo3-age-rise" / "dl" / "geo"
cnt = pd.read_csv(G / "GSE167186_counts.csv.gz", index_col=0)
titles, chars = [], []
with gzip.open(G / "GSE167186-GPL20301_series_matrix.txt.gz", "rt", errors="replace") as fh:
    for line in fh:
        if line.startswith("!Sample_title"):
            titles = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1"):
            chars.append([x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]])
meta = []
for i, t in enumerate(titles):
    age, grp = None, ""
    for cr in chars:
        m = re.search(r"age:\s*(\d+(?:\.\d+)?)", cr[i], re.I)
        if m:
            age = float(m.group(1))
        if cr[i].lower().startswith("group:"):
            grp = cr[i].split(":", 1)[1].strip()
    if t in cnt.columns and age is not None:
        meta.append(dict(sample=t, age=age, group=grp))
meta = pd.DataFrame(meta)
if meta.empty:
    raise SystemExit("no samples matched between the series matrix and the count matrix")
healthy = meta[~meta.group.str.lower().str.contains("sarcopen")].reset_index(drop=True)
lib = cnt.sum(axis=0)
rows, don = [], pd.DataFrame({"age": healthy.age, "group": healthy.group})
for g in ["FMO3", "FMO2", "EDA2R"]:
    y = np.log2(cnt.loc[g, healthy["sample"]].values / lib[healthy["sample"]].values * 1e6 + 1)
    don[g] = y
    r = stats.spearmanr(healthy.age, y)
    slope = np.polyfit(healthy.age / 10, y, 1)[0]
    rows.append(dict(gene=g, n=len(healthy), age_min=healthy.age.min(), age_max=healthy.age.max(), rho=r.statistic,
                     p=r.pvalue, slope_per_decade=slope, median_cpm=float(np.median(2 ** y - 1))))
pd.DataFrame(rows).to_csv(R / "muscle_gse167186.tsv", sep="\t", index=False, float_format="%.6g")
don.sort_values(["age", "FMO3"]).to_csv(R / "muscle_donors.tsv", sep="\t", index=False, float_format="%.6g")
print(pd.DataFrame(rows).to_string(), "\n", healthy.group.value_counts().to_dict())
