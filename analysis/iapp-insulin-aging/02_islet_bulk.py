"""Bulk islet cohorts from GEO: change per decade of donor age in IAPP relative to INS.

  GSE152111  islet RNA-seq, deposited DESeq-normalized log2 values (66 donors); age (decade) + sex.
  GSE50398   islet microarray, Affymetrix Human Gene 1.0 ST (GPL6244; 89 donors, the arrays of SubSeries GSE50397);
             age + sex; fixed probe sets.
  GSE76894   islet microarray, Affymetrix HG-U133 Plus 2.0 (GPL570; 103 donors); age + sex + type 2 diabetes; for each
             gene the probe set with the highest mean signal.
Ordinary least squares with HC3 standard errors; P values and 95% intervals from the t distribution with the residual
degrees of freedom. Positive controls: CDKN2A against age in every cohort, and IAPP/INS against type 2 diabetes in
GSE76894. Writes results/islet_bulk_models.tsv (dataset, feature, term, subset, n, beta, se, ci_lo, ci_hi, p),
results/islet_bulk_cohorts.tsv (donors, age range, type 2 diabetes count), and results/gse152111_donors.tsv.
"""
import gzip
import io
import os
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.regression.linear_model import OLS
from statsmodels.tools.tools import add_constant
from scipy.stats import t as T

A = Path(__file__).resolve().parent
RES = A / "results"
RES.mkdir(exist_ok=True)
DD = Path(os.environ.get("BB_DATA", "data")) / "iapp-insulin-aging"
G = DD / "geo"
rows = []
cohorts = []


def fit(ds, feat, y, X, term="age10", subset="all"):
    w = pd.concat([y.rename("y"), X], axis=1).dropna()
    Xm = add_constant(w.drop(columns="y").astype(float))
    r = OLS(w.y.astype(float).values, Xm.values).fit(cov_type="HC3")
    i = list(Xm.columns).index(term)
    b, se, df = r.params[i], r.bse[i], r.df_resid
    q = T.ppf(0.975, df)
    p = 2 * T.sf(abs(b / se), df)
    rows.append(dict(dataset=ds, feature=feat, term=term, subset=subset, n=len(w), beta=b, se=se, ci_lo=b - q * se,
                     ci_hi=b + q * se, p=p))
    print(f"{ds:9s} {feat:12s} {term:6s} {subset:7s} n={len(w)} beta={b:+.4f} se={se:.4f} p={p:.3g}")


def series_chars(path):
    """Sample characteristics of a GEO series matrix as a DataFrame indexed by GSM, plus titles."""
    meta = {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("!Sample_geo_accession"):
                meta["gsm"] = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                meta["title"] = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                v = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                key = [x.split(":")[0].strip() for x in v if x][0]
                meta[key] = [x.split(":", 1)[1].strip() if ":" in x else np.nan for x in v]
            elif line.startswith("!series_matrix_table_begin"):
                break
    return pd.DataFrame(meta).set_index("gsm")


def series_table(path):
    with gzip.open(path, "rt") as fh:
        lines = fh.read().split("\n")
    s = lines.index("!series_matrix_table_begin") + 1
    e = lines.index("!series_matrix_table_end")
    x = pd.read_csv(io.StringIO("\n".join(lines[s:e])), sep="\t", index_col=0)
    x.index = x.index.astype(str)
    return x


# GSE152111: islet RNA-seq. Genes are taken by Ensembl ID (symbol -> ID from the GTEx gene table, first occurrence).
gt = pd.read_csv(DD / "gtex" / "gene_tpm_2017-06-05_v8_pancreas.gct.gz", sep="\t", skiprows=2, usecols=["Name", "Description"])
gt["ens"] = gt.Name.str.split(".").str[0]
WANT = ["IAPP", "INS", "PCSK1", "G6PC2", "SLC30A8", "ABCC8", "CDKN2A"]
ens = gt[gt.Description.isin(WANT)].drop_duplicates("Description").set_index("Description").ens
raw = pd.read_excel(G / "GSE152111_hg38-islets-deseq-all-entities.xlsx", sheet_name=0, engine="openpyxl")
raw = raw.set_index("Gene ID")
sc = [c for c in raw.columns if str(c)[0] == "S" and str(c)[1:].isdigit()]
x = raw[sc].apply(pd.to_numeric, errors="raise")
e = x.loc[ens[WANT].values].T
e.columns = WANT
m = series_chars(G / "GSE152111_series_matrix.txt.gz").set_index("title").loc[e.index]
age = m["donor age (yrs)"].astype(float)
male = (m["donor gender (m=male; f=female)"].str.upper() == "M").astype(float)
print("GSE152111 donors", len(m), "age", age.min(), age.max())
cohorts.append(dict(dataset="GSE152111", n=len(m), age_min=age.min(), age_max=age.max(), n_t2d=np.nan))
X = pd.DataFrame({"age10": age / 10, "male": male})
feats = {"IAPP/INS": e.IAPP - e.INS, "IAPP/PCSK1": e.IAPP - e.PCSK1, "PCSK1/INS": e.PCSK1 - e.INS,
         "G6PC2/INS": e.G6PC2 - e.INS, "SLC30A8/INS": e.SLC30A8 - e.INS, "ABCC8/INS": e.ABCC8 - e.INS,
         "CDKN2A": e.CDKN2A}
for k, y in feats.items():
    fit("GSE152111", k, y, X)
ad = age >= 18
for k in ["IAPP/INS", "IAPP/PCSK1"]:
    fit("GSE152111", k, feats[k][ad], X[ad], subset="adults")
pd.DataFrame({"age": age.values, "log2_IAPP_INS": feats["IAPP/INS"].values}).sort_values("age", kind="stable").to_csv(
    RES / "gse152111_donors.tsv", sep="\t", index=False, float_format="%.6f")

# GSE50398: Human Gene 1.0 ST transcript clusters (INS is the INS-IGF2 cluster 7945688).
PROBES = {"7954377": "IAPP", "7945688": "INS", "8113234": "PCSK1", "8160441": "CDKN2A"}
ch = series_chars(G / "GSE50398-GPL6244_series_matrix.txt.gz")
tb = series_table(G / "GSE50398-GPL6244_series_matrix.txt.gz")
ex = tb.loc[list(PROBES)].T.rename(columns=PROBES).astype(float)
ch = ch.loc[ex.index]
X = pd.DataFrame({"age10": ch.age.astype(float) / 10, "male": (ch.gender.str.lower() == "male").astype(float)})
print("GSE50398 donors", len(ch))
cohorts.append(dict(dataset="GSE50398", n=len(ch), age_min=X.age10.min() * 10, age_max=X.age10.max() * 10, n_t2d=np.nan))
fit("GSE50398", "IAPP/INS", ex.IAPP - ex.INS, X)
fit("GSE50398", "IAPP/PCSK1", ex.IAPP - ex.PCSK1, X)
fit("GSE50398", "CDKN2A", ex.CDKN2A, X)

# GSE76894: HG-U133 Plus 2.0; probe set with the highest mean signal per gene.
ch = series_chars(G / "GSE76894_series_matrix.txt.gz")
tb = series_table(G / "GSE76894_series_matrix.txt.gz")
with gzip.open(G / "GPL570.annot.gz", "rt") as fh:
    lines = fh.read().split("\n")
s = lines.index("!platform_table_begin") + 1
t_end = lines.index("!platform_table_end")
an = pd.read_csv(io.StringIO("\n".join(lines[s:t_end])), sep="\t", usecols=["ID", "Gene symbol"], dtype=str)
an = an[an["Gene symbol"].isin(["IAPP", "INS", "PCSK1", "CDKN2A"])]
sub = tb.loc[tb.index.intersection(an.ID)].astype(float)
sub["gene"] = an.set_index("ID").loc[sub.index, "Gene symbol"]
sub["mean"] = sub.drop(columns="gene").mean(axis=1)
best = sub.sort_values("mean", ascending=False).drop_duplicates("gene").set_index("gene")
print("GSE76894 probe sets", best.drop(columns="mean").index.tolist(), sub.sort_values("mean", ascending=False).drop_duplicates("gene").index.tolist())
ex = best.drop(columns="mean").T
ch = ch.loc[ex.index]
t2d_col = [k for k in ch.columns if k.startswith("diabetes status")][0]
X = pd.DataFrame({"age10": pd.to_numeric(ch["age (years)"]) / 10, "female": (ch["gender (m/f)"] == "F").astype(float),
                  "t2d": ch[t2d_col].str.contains("T2D").astype(float)})
print("GSE76894 donors", len(ch), "T2D", int(X.t2d.sum()))
cohorts.append(dict(dataset="GSE76894", n=len(ch), age_min=X.age10.min() * 10, age_max=X.age10.max() * 10,
                    n_t2d=int(X.t2d.sum())))
fit("GSE76894", "IAPP/INS", ex.IAPP - ex.INS, X)
fit("GSE76894", "IAPP/PCSK1", ex.IAPP - ex.PCSK1, X)
fit("GSE76894", "CDKN2A", ex.CDKN2A, X)
fit("GSE76894", "IAPP/INS", ex.IAPP - ex.INS, X, term="t2d")

pd.DataFrame(rows).to_csv(RES / "islet_bulk_models.tsv", sep="\t", index=False, float_format="%.10g")
pd.DataFrame(cohorts).to_csv(RES / "islet_bulk_cohorts.tsv", sep="\t", index=False, float_format="%.6g")
