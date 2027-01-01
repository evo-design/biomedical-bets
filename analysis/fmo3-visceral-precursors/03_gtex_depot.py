"""Visceral against subcutaneous fat: does the FMO3 difference between depots of the same donor change with age (GTEx v8)?

    python3 analysis/fmo3-visceral-precursors/03_gtex_depot.py

For donors with both depots (each sample with RIN and ischemic time), y = log2((1 + TPM visceral) / (1 + TPM
subcutaneous)) is regressed on age (bracket midpoint, per decade) with the visceral sample's sex, Hardy death class,
collection center, RIN and ischemic time plus the subcutaneous sample's RIN and ischemic time, with HC3 standard errors.
Variants: no covariates, each sex alone, and adding the depot differences of eight cell-type marker genes. Single-depot
slopes use the per-tissue model (all donors of that depot).

Writes results/gtex_depot.tsv and results/gtex_depot_summary.tsv.
"""
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.regression.linear_model import OLS

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
R.mkdir(exist_ok=True)
DL = DATA / "fmo3-visceral-precursors" / "dl"
G = DL / "gtex"
FMO3 = "ENSG00000007933"
MARKERS = ["ADIPOQ", "PLIN1", "PDGFRA", "DCN", "PTPRC", "PECAM1", "MSLN", "KRT19"]
VIS, SUB = "Adipose - Visceral (Omentum)", "Adipose - Subcutaneous"

h = pd.read_csv(DL / "hgnc_complete_set.tsv", sep="\t", low_memory=False)
ens = dict(zip(h.symbol, h.ensembl_gene_id))
want = {FMO3: "FMO3", **{ens[g]: g for g in MARKERS}}
sa = pd.read_csv(G / "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt", sep="\t", index_col=0, low_memory=False)
sp = pd.read_csv(G / "GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt", sep="\t", index_col=0)
with gzip.open(G / "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz", "rt") as fh:
    fh.readline()
    fh.readline()
    samples = fh.readline().rstrip("\n").split("\t")[2:]
    vals = {}
    for line in fh:
        a, b, rest = line.split("\t", 2)
        e = a.split(".")[0]
        if e in want and not a.endswith("_PAR_Y"):
            assert want[e] not in vals, e
            vals[want[e]] = np.array(rest.split("\t"), dtype=np.float64)
assert set(vals) == set(want.values()), set(want.values()) - set(vals)
X = pd.DataFrame(vals, index=samples)
meta = sa.loc[samples, ["SMTSD", "SMRIN", "SMTSISCH", "SMCENTER"]].copy()
meta["donor"] = ["-".join(s.split("-")[:2]) for s in samples]
meta = meta.join(sp, on="donor")
meta["age_dec"] = (meta.AGE.str[:2].astype(float) + 5 - 45) / 10.0


def design(m):
    cov = pd.get_dummies(pd.DataFrame({"sex": m.SEX.astype(str), "hardy": m.DTHHRDY.fillna(-1).astype(int).astype(str),
                                       "center": m.SMCENTER.fillna("NA").astype(str)}), drop_first=True, dtype=float)
    return np.column_stack([np.ones(len(m)), m.SMRIN.values, m.SMTSISCH.values / 60.0, cov.values])


def fit_row(label, y, D, n):
    f = OLS(y, D).fit(cov_type="HC3")
    return dict(model=label, n=n, slope=f.params[0], lo=f.conf_int()[0][0], hi=f.conf_int()[0][1], p=f.pvalues[0])


rows = []
depot = {}
for t in [VIS, SUB]:
    m = meta[meta.SMTSD == t].dropna(subset=["SMRIN", "SMTSISCH"])
    assert m.donor.is_unique
    y = np.log2(1 + X.loc[m.index, "FMO3"].values)
    rows.append(fit_row("single_" + ("visceral" if t == VIS else "subcutaneous"), y,
                        np.column_stack([m.age_dec.values, design(m)]), len(m)))
    depot[t] = m.assign(sample=m.index).set_index("donor")
common = depot[VIS].index.intersection(depot[SUB].index)
v, s = depot[VIS].loc[common], depot[SUB].loc[common]
assert (v.AGE.values == s.AGE.values).all()
xv, xs = X.loc[v["sample"], "FMO3"].values, X.loc[s["sample"], "FMO3"].values
y = np.log2((1 + xv) / (1 + xs))
D = np.column_stack([v.age_dec.values, design(v), s.SMRIN.values, s.SMTSISCH.values / 60.0])
rows.append(fit_row("depot_difference", y, D, len(y)))
loo = [np.linalg.lstsq(np.delete(D, i, 0), np.delete(y, i), rcond=None)[0][0] for i in range(len(y))]
rows.append(fit_row("depot_difference_no_covariates", y, np.column_stack([v.age_dec.values, np.ones(len(y))]), len(y)))
for code, sx in [(1, "male"), (2, "female")]:
    k = (v.SEX == code).values
    Dk = np.column_stack([v.age_dec.values[k], design(v[k]), s.SMRIN.values[k], s.SMTSISCH.values[k] / 60.0])
    rows.append(fit_row("depot_difference_" + sx, y[k], Dk, int(k.sum())))
Mv = np.log2(1 + X.loc[v["sample"], MARKERS].values)
Ms = np.log2(1 + X.loc[s["sample"], MARKERS].values)
rows.append(fit_row("depot_difference_markers", y, np.column_stack([D, Mv - Ms]), len(y)))
T = pd.DataFrame(rows)
T.to_csv(R / "gtex_depot.tsv", sep="\t", index=False, float_format="%.6g")
pd.Series(dict(pairs=len(y), loo_min=min(loo), loo_max=max(loo), median_tpm_visceral=float(np.median(xv)),
               median_tpm_subcutaneous=float(np.median(xs)), frac_subcutaneous_higher=float((xs > xv).mean()),
               males=int((v.SEX == 1).sum()), females=int((v.SEX == 2).sum()))).to_csv(
    R / "gtex_depot_summary.tsv", sep="\t", header=["value"], float_format="%.6g")
print(T.to_string())
print(open(R / "gtex_depot_summary.tsv").read())
