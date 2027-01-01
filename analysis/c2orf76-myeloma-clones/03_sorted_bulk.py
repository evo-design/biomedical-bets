"""Normal plasma-cell maturation against clonal plasma cells in sorted bulk RNA (GSE175384, Alameda et al. 2021).

    python 03_sorted_bulk.py

GSE175384 holds bulk MARS-seq of FACS-sorted plasma cells: five maturation subsets of healthy-adult marrow plasma cells
(CD39+CD19+CD81+, the least mature, through CD19-CD81- with or without CD56, the most mature), blood plasmablasts and
circulating plasma cells, and clonal plasma cells of patients with MGUS, myeloma and AL amyloidosis. C2orf76 is
measured as counts over GAPDH + ACTB + PPIA counts (housekeeping ratio, primary) and as counts per million non-IG
counts. Clonal plasma cells are compared with the most mature normal subsets (stages 4-5, CD19-CD81-), which share the
clone's CD19-CD81- surface phenotype. Writes results/gse175384_samples.tsv and results/gse175384_tests.tsv.
"""
import gzip
import re

import numpy as np
import pandas as pd
from scipy import stats

from common import GEO, RES, HK, is_ig

RES.mkdir(parents=True, exist_ok=True)
sm = {}
with gzip.open(GEO / "GSE175384_series_matrix.txt.gz", "rt") as fh:
    for line in fh:
        if line.startswith("!Sample_title") or line.startswith("!Sample_description"):
            sm[line.split("\t")[0]] = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
lab = dict(zip(sm["!Sample_description"], sm["!Sample_title"]))
C = pd.read_csv(GEO / "GSE175384_Counts.txt.gz", sep="\t", index_col=0)
assert set(C.columns) <= set(lab), set(C.columns) - set(lab)
grp = pd.Series({c: re.sub(r"^RNAseq\d+_", "", lab[c]) for c in C.columns})
STAGE = {"HA_CD39posCD19posCD81posCD56neg_PCs": 1, "HA_CD39negCD19posCD81posCD56neg_PCs": 2,
         "HA_CD39negCD19negCD81posCD56neg_PCs": 3, "HA_CD39negCD19negCD81negCD56neg_PCs": 4,
         "HA_CD39negCD19negCD81negCD56pos_PCs": 5}
for g in ["C2orf76", "CD19", "CD81", "ENTPD1", "NCAM1"] + HK:
    if g not in C.index:
        raise SystemExit(f"{g} missing from the count rows")
nonig = C.loc[~is_ig(C.index)].sum(axis=0)
hk = C.loc[HK].sum(axis=0)
V = pd.DataFrame({"group": grp, "nonig": nonig, "hk": hk, "c2orf76_counts": C.loc["C2orf76"]})
V["c2orf76_hk"] = C.loc["C2orf76"] / hk
V["c2orf76_cpm"] = C.loc["C2orf76"] / nonig * 1e6
for g in ["CD19", "CD81", "ENTPD1", "NCAM1"]:
    V[g + "_cpm"] = C.loc[g] / nonig * 1e6
V["stage"] = V.group.map(STAGE)
V.index.name = "sample"
V.sort_index().to_csv(RES / "gse175384_samples.tsv", sep="\t", float_format="%.6g")
print(grp.value_counts().to_string())

hbm = V.index[V.stage.notna()]
s12 = V.index[V.stage.isin([1, 2])]
s45 = V.index[V.stage.isin([4, 5])]
pb = V.index[V.group.str.startswith("HA_Plasmablasts")]
mg, mm, al = (V.index[V.group == g] for g in ["MGUS_CPP", "MM_CPP", "AL_CPP"])
clon = mg.union(mm)


def cmp(a, b, col, la, lb):
    x, y = V.loc[a, col], V.loc[b, col]
    u = stats.mannwhitneyu(x, y, alternative="greater")
    return [la, lb, col, len(x), len(y), x.mean() / y.mean(), u.statistic / (len(x) * len(y)), u.pvalue]


rows = []
for col in ["c2orf76_hk", "c2orf76_cpm"]:
    rows += [cmp(s45, s12, col, "normal stages 4-5", "normal stages 1-2"),
             cmp(hbm, pb, col, "normal marrow (all stages)", "blood plasmablasts"),
             cmp(clon, s45, col, "clonal MGUS + myeloma", "normal stages 4-5"),
             cmp(mg, s45, col, "clonal MGUS", "normal stages 4-5"),
             cmp(mm, s45, col, "clonal myeloma", "normal stages 4-5"),
             cmp(al, s45, col, "clonal AL", "normal stages 4-5")]
R = pd.DataFrame(rows, columns=["group_a", "group_b", "measure", "n_a", "n_b", "fold_mean", "auc_a_gt_b", "p1"])
R.to_csv(RES / "gse175384_tests.tsv", sep="\t", index=False, float_format="%.6g")
pd.set_option("display.width", 200)
print(R.to_string(index=False, float_format=lambda x: f"{x:.4g}"))
print("sorted-label check (group mean CPM):")
print(V.groupby("group")[["CD19_cpm", "CD81_cpm", "ENTPD1_cpm", "NCAM1_cpm"]].mean().round(1).to_string())
