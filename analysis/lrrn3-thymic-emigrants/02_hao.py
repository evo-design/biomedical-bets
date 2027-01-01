"""CD31 protein test in the Hao et al. 2021 CITE-seq PBMC data (GSE164378, 3' arm, 8 donors, 3 time points).

Heavy (streams a 1.1 GB MatrixMarket file; runs in compute.sbatch). Within cells annotated CD4 Naive (celltype.l2),
cells in the top tercile of CD31 protein (log1p of ADT counts per 10,000 ADT counts, terciles within each donor and
time point) are compared with cells in the bottom tercile for LRRN3 RNA detection, by a Mantel-Haenszel log odds ratio
with strata donor-time x RNA count quintile. Also: a donor bootstrap (1,000 resamples, seed 1), per-donor odds
ratios, the same statistic for genes detected in 0.5 to 2 times as many cells as LRRN3, reference genes, and a CD38
protein version.

Writes results/hao_summary.tsv, results/hao_genes.tsv, results/hao_donors.tsv, and
DATA/lrrn3-thymic-emigrants/work/hao_<marker>_matched.tsv.gz.
"""
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "lrrn3-thymic-emigrants"
D = DATA / SLUG / "dl" / "hao"
R = HERE / "results"
W = DATA / SLUG / "work"
R.mkdir(exist_ok=True)
W.mkdir(parents=True, exist_ok=True)

meta = pd.read_csv(D / "GSE164378_sc.meta.data_3P.csv.gz", index_col=0)
bc = pd.read_csv(D / "GSM5008737_RNA_3P-barcodes.tsv.gz", header=None)[0].values
assert (bc == pd.read_csv(D / "GSM5008738_ADT_3P-barcodes.tsv.gz", header=None)[0].values).all()
feat = pd.read_csv(D / "GSM5008737_RNA_3P-features.tsv.gz", header=None, sep="\t")[0].values
adtf = pd.read_csv(D / "GSM5008738_ADT_3P-features.tsv.gz", header=None, sep="\t")[0].values
meta = meta.reindex(bc)
naive = np.flatnonzero(meta["celltype.l2"].values == "CD4 Naive")
print("cells", len(bc), "CD4 Naive", len(naive), flush=True)
colmap = -np.ones(len(bc), dtype=np.int64)
colmap[naive] = np.arange(len(naive))


def read_mtx(path):
    """Stream a gzipped MatrixMarket file (features x barcodes); keep CD4 Naive columns as cells x features CSR."""
    with gzip.open(path, "rt") as fh:
        line = fh.readline()
        while line.startswith("%"):
            line = fh.readline()
        nr, nc, nnz = map(int, line.split())
    I, J, V = [], [], []
    tot = np.zeros(nc)
    n = 0
    rd = pd.read_csv(path, sep=" ", comment="%", header=None, skiprows=1, names=["i", "j", "v"],
                     dtype={"i": np.int32, "j": np.int32, "v": np.float32}, chunksize=40_000_000)
    for k, ch in enumerate(rd):
        if k == 0:
            ch = ch.iloc[1:]
        i, j, v = ch.i.values - 1, ch.j.values - 1, ch.v.values
        tot += np.bincount(j, weights=v, minlength=nc)
        m = colmap[j] >= 0
        I.append(colmap[j[m]])
        J.append(i[m])
        V.append(v[m])
        n += len(ch)
    assert n == nnz, (n, nnz)
    return sp.csr_matrix((np.concatenate(V), (np.concatenate(I), np.concatenate(J))), shape=(len(naive), nr)), tot


adt, adt_tot = read_mtx(D / "GSM5008738_ADT_3P-matrix.mtx.gz")
rna, rna_tot = read_mtx(D / "GSM5008737_RNA_3P-matrix.mtx.gz")
print("loaded", adt.shape, rna.shape, flush=True)
m = meta.iloc[naive].copy()
m["rna_tot"] = rna_tot[naive]
m["adt_tot"] = adt_tot[naive]
assert np.corrcoef(m.rna_tot, m.nCount_RNA)[0, 1] > 0.999


def adt_norm(names):
    idx = [int(np.flatnonzero(adtf == n)[0]) for n in names]
    return np.log1p(np.asarray(adt[:, idx].sum(1)).ravel() / m["adt_tot"].values * 1e4)


m["cd31"] = adt_norm(["CD31"])
m["cd38"] = adt_norm(["CD38-1", "CD38-2"])
m["grp"] = m["donor"].astype(str) + "_" + m["time"].astype(str)
B = rna.copy()
B.data = (B.data > 0).astype(np.float32)
B.eliminate_zeros()
det = np.asarray(B.astype(np.float64).mean(0)).ravel()  # float64 mean; a float32 sparse mean accumulates rounding error


def gi(g):
    w = np.flatnonzero(feat == g)
    assert len(w) == 1, g
    return int(w[0])


def split(marker):
    q = m.groupby("grp")[marker].transform(lambda x: pd.qcut(x.rank(method="first"), 3, labels=False)).values
    uq = m.groupby("grp")["rna_tot"].transform(lambda x: pd.qcut(x.rank(method="first"), 5, labels=False)).values
    strat, _ = pd.factorize(m["grp"].values + "#" + pd.Series(uq).astype(str).values)
    return q != 1, q == 2, strat


def mh(keep, hi, strat, cols, donors_sel=None):
    k = keep.copy()
    if donors_sel is not None:
        k &= np.isin(m["donor"].values, donors_sel)
    idx = np.flatnonzero(k)
    s, h = strat[idx], hi[idx]
    ns = strat.max() + 1
    P = sp.csr_matrix((np.ones(h.sum()), (s[h], np.arange(len(idx))[h])), shape=(ns, len(idx)))
    N0 = sp.csr_matrix((np.ones((~h).sum()), (s[~h], np.arange(len(idx))[~h])), shape=(ns, len(idx)))
    Bc = B[idx][:, cols]
    A = np.asarray((P @ Bc).todense())
    C = np.asarray((N0 @ Bc).todense())
    n1 = np.asarray(P.sum(1)).ravel()[:, None]
    n0 = np.asarray(N0.sum(1)).ravel()[:, None]
    Nn = np.maximum(n1 + n0, 1)
    return np.log((A * (n0 - C) / Nn).sum(0) / ((n1 - A) * C / Nn).sum(0))


il = gi("LRRN3")
REFG = ["CCR7", "SELL", "LEF1", "TCF7", "SATB1", "SOX4", "PECAM1", "TOX", "CR2", "PTK7"]
rng = np.random.default_rng(1)
donors = np.unique(m["donor"].values)
rows, genes, drows = [], [], []
for marker in ["cd31", "cd38"]:
    keep, hi, strat = split(marker)
    lor = float(mh(keep, hi, strat, [il])[0])
    idx = np.flatnonzero(keep)
    y = np.asarray(B[idx, il].todense()).ravel() > 0
    df = pd.DataFrame({"d": m["donor"].values[idx], "s": strat[idx], "h": hi[idx], "y": y})
    df["a"], df["b"] = df.h & df.y, df.h & ~df.y
    df["c"], df["dd"] = ~df.h & df.y, ~df.h & ~df.y
    g = df.groupby(["d", "s"])[["a", "b", "c", "dd"]].sum()
    nn = g.sum(axis=1).clip(lower=1)
    g["num"], g["den"] = g.a * g.dd / nn, g.b * g.c / nn
    per = g.groupby(level=0)[["num", "den"]].sum().reindex(donors)
    boots = []
    for _ in range(1000):
        w = pd.Series(rng.choice(donors, len(donors), replace=True)).value_counts().reindex(donors).fillna(0).values
        boots.append(np.log((per.num.values * w).sum() / (per.den.values * w).sum()))
    d0 = det[il]
    cand = np.flatnonzero((det >= 0.5 * d0) & (det <= 2 * d0))
    T = pd.DataFrame({"gene": feat[cand], "det": det[cand], "logor": mh(keep, hi, strat, cand)})
    T = T.sort_values("logor", ascending=False).reset_index(drop=True)
    T["rank"] = np.arange(1, len(T) + 1)
    T.to_csv(W / f"hao_{marker}_matched.tsv.gz", sep="\t", index=False, float_format="%.6g")
    perd = {d: float(mh(keep, hi, strat, [il], donors_sel=[d])[0]) for d in donors}
    for d, v in perd.items():
        drows.append(dict(marker=marker, donor=d, logor=v))
    for gname in REFG:
        genes.append(dict(marker=marker, gene=gname, logor=float(mh(keep, hi, strat, [gi(gname)])[0])))
    rows.append(dict(marker=marker, n_cells=len(m), n_cells_used=int(keep.sum()), lrrn3_det=float(d0), logor=lor,
                     boot_lo=float(np.percentile(boots, 2.5)), boot_hi=float(np.percentile(boots, 97.5)),
                     rank=int(T.loc[T.gene == "LRRN3", "rank"].iloc[0]), n_matched=len(T),
                     donors_pos=int(sum(v > 0 for v in perd.values())), n_donors=len(perd)))
    print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(R / "hao_summary.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(genes).to_csv(R / "hao_genes.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(drows).to_csv(R / "hao_donors.tsv", sep="\t", index=False, float_format="%.6g")
print("done", flush=True)
