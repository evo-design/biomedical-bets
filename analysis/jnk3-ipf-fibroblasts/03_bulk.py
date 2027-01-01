"""MAPK10 in three bulk IPF lung cohorts, before and after adjusting for ciliated-cell signal.

Cohorts: GSE134692 (RNA-seq; author raw counts, genes with CPM > 1 in at least 5 samples, log2(CPM + 1)), GSE53845
(Agilent) and GSE110147 (Affymetrix HuGene) series-matrix values, probes collapsed to gene symbols by the mean
(probes mapped to several genes dropped). Per gene: log2 fold change (difference of group means) with a Welch test,
and least squares y ~ IPF + ciliated score, where the ciliated score is the mean z score of FOXJ1, CAPS, TPPP3,
RSPH1, SNTN, C20orf85, PIFO, and DNAH5 across the cohort's samples.

Writes results/bulk_mapk10.tsv.
"""
import gzip
import io

import numpy as np
import pandas as pd
from scipy import stats

from common import CIL_BULK, DL, RES, ols

G = DL / "geo"


def series_matrix(path):
    meta, rows, inside = {}, [], False
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                inside = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if inside:
                rows.append(line.rstrip("\n").split("\t"))
            elif line.startswith("!Sample_"):
                meta.setdefault(line.split("\t")[0], []).append(
                    [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]])
    hdr = [x.strip('"') for x in rows[0]]
    df = pd.DataFrame([r[1:] for r in rows[1:]], index=[r[0].strip('"') for r in rows[1:]], columns=hdr[1:])
    return meta, df.apply(pd.to_numeric, errors="coerce")


def annot(path):
    with gzip.open(path, "rt") as f:
        lines = [x for x in f if not x.startswith(("!", "#", "^"))]
    return pd.read_csv(io.StringIO("".join(lines)), sep="\t", dtype=str).set_index("ID")["Gene symbol"].dropna()


def collapse(df, sym):
    s = sym.reindex(df.index)
    df = df[s.notna() & ~s.astype(str).str.contains("///")]
    return df.assign(_s=s[df.index].values).groupby("_s").mean()


def char_row(meta, key):
    return next(c for c in meta["!Sample_characteristics_ch1"] if any(key in x for x in c))


def analyze(name, X, grp):
    X = X[grp.index]
    ipf, ctl = grp.index[grp == 1], grp.index[grp == 0]
    z = X.sub(X.mean(axis=1), axis=0).div(X.std(axis=1) + 1e-9, axis=0)
    cil_genes = [g for g in CIL_BULK if g in z.index]
    cil = z.loc[cil_genes].mean()
    out = []
    for g in ["MAPK10", "COL1A1"]:
        y = X.loc[g]
        w = stats.ttest_ind(y[ipf], y[ctl], equal_var=False)
        b0, se0, p0, _ = ols(y, [grp.astype(float)])
        b1, se1, p1, dof1 = ols(y, [grp.astype(float), cil])
        out.append(dict(cohort=name, gene=g, n_ipf=len(ipf), n_ctl=len(ctl), n_cil_genes=len(cil_genes),
                        lfc=y[ipf].mean() - y[ctl].mean(), welch_p=w.pvalue,
                        raw_coef=b0[1], raw_se=se0[1], raw_p=p0[1],
                        ciladj_coef=b1[1], ciladj_se=se1[1], ciladj_p=p1[1], ciladj_dof=dof1,
                        r_with_cil=np.corrcoef(y, cil)[0, 1], cil_score_diff=cil[ipf].mean() - cil[ctl].mean()))
    return out


rows = []
# GSE134692 RNA-seq
cnt = pd.read_csv(G / "GSE134692_raw_counts.txt.gz", sep="\t", index_col=0)
ann = pd.read_csv(G / "GSE134692_gene_annotation.txt.gz", sep="\t", index_col=0)
des = pd.read_csv(G / "GSE134692_design.txt.gz", sep="\t", index_col=0)
cnt = cnt.groupby(ann.reindex(cnt.index)["GeneName"]).sum()
cpm = cnt / cnt.sum() * 1e6
lc = np.log2(cpm[(cpm > 1).sum(1) >= 5] + 1)
des = des.loc[[x for x in lc.columns if x in des.index]]
grp = des.DiseaseStatus.map({"IPF": 1, "Normal": 0}).dropna().astype(int)
rows += analyze("GSE134692", lc, grp)

# GSE53845 Agilent GPL6480
meta, df = series_matrix(G / "GSE53845_series_matrix.txt.gz")
dx = char_row(meta, "diagnosis")
grp = pd.Series([1 if "IPF" in x else (0 if "control" in x.lower() else np.nan) for x in dx],
                index=df.columns).dropna().astype(int)
rows += analyze("GSE53845", collapse(df, annot(G / "GPL6480.annot.gz")), grp)

# GSE110147 Affymetrix GPL6244
meta, df = series_matrix(G / "GSE110147_series_matrix.txt.gz")
ds = char_row(meta, "disease")
grp = pd.Series([1 if x.lower().endswith("idiopathic pulmonary fibrosis")
                 else (0 if ("control" in x.lower() or "normal" in x.lower()) else np.nan) for x in ds],
                index=df.columns).dropna().astype(int)
rows += analyze("GSE110147", collapse(df, annot(G / "GPL6244.annot.gz")), grp)

R = pd.DataFrame(rows)
R.to_csv(RES / "bulk_mapk10.tsv", sep="\t", index=False, float_format="%.6g")
print(R.round(4).to_string())
