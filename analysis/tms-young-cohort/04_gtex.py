"""Length-age correlation in GTEx v8 tissues (context for the mouse result).
Per tissue with >= 40 samples (cell lines excluded): per-gene least squares of log2(TPM + 0.1) on age (decade
midpoint), M1 with age only and M2 adding sex, RIN, ischemic time, and Hardy scale; protein-coding genes with mean
log2(TPM + 0.1) > log2(1.1); statistic = Spearman correlation of the age t statistics with log10 gene span."""
import gzip
import json

import numpy as np
import pandas as pd
from scipy import stats

from common import GTEX, HUMAN_SPANS, MIN_GTEX_SAMPLES, RES

arch = pd.read_csv(HUMAN_SPANS, sep="\t").set_index("gene_id")
pc = set(arch.index)
sa = pd.read_csv(GTEX / "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt", sep="\t", low_memory=False)
sp_ = pd.read_csv(GTEX / "GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt", sep="\t")
sa["SUBJID"] = sa["SAMPID"].str.split("-").str[:2].str.join("-")
meta = sa.merge(sp_, on="SUBJID", how="inner").set_index("SAMPID")
meta["age"] = meta["AGE"].map({"20-29": 25, "30-39": 35, "40-49": 45, "50-59": 55, "60-69": 65, "70-79": 75}).astype(float)

ids, rows = [], []
with gzip.open(GTEX / "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz", "rt") as f:
    f.readline(); f.readline()
    cols = f.readline().rstrip("\n").split("\t")[2:]
    for line in f:
        i = line.index("\t")
        gv = line[:i]
        if gv.endswith("_PAR_Y"):
            continue
        g = gv.split(".")[0]
        if g not in pc:
            continue
        j = line.index("\t", i + 1)
        ids.append(g)
        rows.append(np.array(line[j + 1:].split("\t"), dtype=np.float32))
X = np.vstack(rows)
del rows
ids = np.array(ids)
_, first = np.unique(ids, return_index=True)
keep = np.sort(first)
X, ids = X[keep], ids[keep]
cols = np.array(cols)
inmeta = np.isin(cols, meta.index.values)
X, cols = X[:, inmeta], cols[inmeta]
meta = meta.loc[cols]
lgspan = np.log10(arch.loc[ids, "span"].values.astype(float))
print("matrix", X.shape, flush=True)


def ols_t(Y, D):
    n, p = D.shape
    Q, R = np.linalg.qr(D)
    B = np.linalg.solve(R, Q.T @ Y.T)
    res = Y.T - D @ B
    s2 = (res ** 2).sum(0) / (n - p)
    Rinv = np.linalg.inv(R)
    return B[1] / np.sqrt(s2 * (Rinv @ Rinv.T)[1, 1])


def design(m, adjust):
    c = [np.ones(len(m)), (m["age"].values - m["age"].mean()) / 10]
    if adjust:
        if m["SEX"].nunique() > 1:
            c.append((m["SEX"].values == 2).astype(float))
        for k in ["SMRIN", "SMTSISCH"]:
            v = pd.to_numeric(m[k], errors="coerce").astype(float).values
            v = np.where(np.isnan(v), np.nanmedian(v), v)
            if v.std() > 0:
                c.append((v - v.mean()) / v.std())
        h = m["DTHHRDY"].fillna(-1).astype(int).values
        for lv in sorted(set(h))[1:]:
            c.append((h == lv).astype(float))
    D = np.column_stack(c)
    _, R = np.linalg.qr(D)
    ok = np.abs(np.diag(R)) > 1e-8
    ok[:2] = True
    return D[:, ok]


tissues = sorted(t for t, n in meta["SMTSD"].value_counts().items() if n >= MIN_GTEX_SAMPLES and not t.startswith("Cells -"))
rec = []
for t in tissues:
    idx = np.where(meta["SMTSD"].values == t)[0]
    m = meta.iloc[idx]
    Y = np.log2(X[:, idx].astype(np.float64) + 0.1)
    filt = Y.mean(1) > np.log2(1.1)
    r = {"tissue": t, "brain": t.startswith("Brain -"), "n": len(idx), "genes": int(filt.sum())}
    for nm, adj in (("M1", False), ("M2", True)):
        tt = ols_t(Y, design(m, adj))
        ok = filt & np.isfinite(tt)
        r[nm] = stats.spearmanr(lgspan[ok], tt[ok]).statistic
    rec.append(r)
    print(t, len(idx), round(r["M1"], 4), round(r["M2"], 4), flush=True)
df = pd.DataFrame(rec)
df.to_csv(RES / "gtex_tissues.tsv", sep="\t", index=False, float_format="%.6g")
summ = {}
for c in ("M1", "M2"):
    nb, br = df[~df.brain][c], df[df.brain][c]
    summ[c] = {"nonbrain_pos": int((nb > 0).sum()), "nonbrain_n": int(len(nb)), "nonbrain_median": float(nb.median()),
               "brain_neg": int((br < 0).sum()), "brain_n": int(len(br)), "brain_median": float(br.median())}
summ["tissues"] = len(df)
json.dump(summ, open(RES / "gtex_summary.json", "w"), indent=1)
print(json.dumps(summ, indent=1))
