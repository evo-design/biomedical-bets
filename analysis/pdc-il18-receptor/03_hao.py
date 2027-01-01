"""Hao et al. 2021 PBMC CITE-seq, 3' RNA (GEO GSE164378, 8 donors): pseudobulk by the authors' level-2 cell types.

Streams the MatrixMarket file once, summing counts per gene and cell type, counting cells with any count, and keeping
per-donor sums for the reported genes. Writes results/hao_celltype.tsv (reported genes: pooled CPM, fraction of cells
detected, percentile rank among one-to-one orthologs) and results/hao_donor.tsv (per donor and cell type)."""
import gzip

import numpy as np
import pandas as pd

from common import HUMAN_GENES, IN, RES, log, orthologs

D = IN / "hao2021"
U = orthologs()
feat = pd.read_csv(D / "GSM5008737_RNA_3P-features.tsv.gz", sep="\t", header=None)
sym = feat[1].astype(str).values
bc = pd.read_csv(D / "GSM5008737_RNA_3P-barcodes.tsv.gz", sep="\t", header=None)[0].values
meta = pd.read_csv(D / "GSE164378_sc.meta.data_3P.csv.gz", index_col=0).reindex(bc)
cts = sorted(meta["celltype.l2"].dropna().unique())
cti = {c: i for i, c in enumerate(cts)}
cell_ct = np.array([cti.get(c, -1) for c in meta["celltype.l2"].values])
donors = sorted(meta["donor"].dropna().unique())
dix = {d: i for i, d in enumerate(donors)}
cell_d = np.array([dix.get(d, -1) for d in meta["donor"].values])
G, C, ND = len(sym), len(cts), len(donors)
goi = [g for g in HUMAN_GENES if g in set(sym)]
goi_of_gene = np.full(G, -1)
for k, g in enumerate(goi):
    goi_of_gene[np.where(sym == g)[0][0]] = k
log("cells", len(bc), "annotated", int((cell_ct >= 0).sum()), "cell types", C, "donors", ND)

sums = np.zeros(G * C)
det = np.zeros(G * C)
lib = np.zeros(len(bc))
dsum = np.zeros(len(goi) * C * ND)
ddet = np.zeros(len(goi) * C * ND)
with gzip.open(D / "GSM5008737_RNA_3P-matrix.mtx.gz", "rt") as f:
    line = f.readline()
    while line.startswith("%"):
        line = f.readline()
    nr, nc, nnz = map(int, line.split())
    assert nr == G and nc == len(bc), (nr, nc)
    seen = 0
    for ch in pd.read_csv(f, sep=" ", header=None, names=["g", "c", "v"], dtype={"g": np.int32, "c": np.int32, "v": np.float64},
                          chunksize=20_000_000):
        g = ch.g.values - 1
        c = ch.c.values - 1
        v = ch.v.values
        lib += np.bincount(c, weights=v, minlength=len(bc))
        ct = cell_ct[c]
        ok = ct >= 0
        key = g[ok] * C + ct[ok]
        sums += np.bincount(key, weights=v[ok], minlength=G * C)
        det += np.bincount(key, weights=(v[ok] > 0).astype(float), minlength=G * C)
        k = goi_of_gene[g]
        ok2 = (k >= 0) & ok & (cell_d[c] >= 0)
        key2 = (k[ok2] * C + ct[ok2]) * ND + cell_d[c][ok2]
        dsum += np.bincount(key2, weights=v[ok2], minlength=dsum.size)
        ddet += np.bincount(key2, weights=(v[ok2] > 0).astype(float), minlength=ddet.size)
        seen += len(ch)
        log("entries read", seen, "of", nnz)
assert seen == nnz

ncell = np.bincount(cell_ct[cell_ct >= 0], minlength=C)
ctlib = np.bincount(cell_ct[cell_ct >= 0], weights=lib[cell_ct >= 0], minlength=C)
S = pd.DataFrame(sums.reshape(G, C), index=sym, columns=cts)
S = S[~S.index.duplicated()]
Dt = pd.DataFrame(det.reshape(G, C), index=sym, columns=cts)
Dt = Dt[~Dt.index.duplicated()]
cpm = S / ctlib * 1e6
frac = Dt / ncell
r = cpm[cpm.index.isin(set(U.hsym))].rank(pct=True, method="average")
rows = []
for g in goi:
    for j, c in enumerate(cts):
        rows.append(dict(dataset="Hao PBMC 3' scRNA-seq", species="human", celltype=c, gene=g, value=float(cpm.at[g, c]), unit="CPM",
                         pct_rank=float(r.at[g, c]) if g in r.index else np.nan, n_universe=int(r.shape[0]),
                         frac_detected=float(frac.at[g, c]), n_cells=int(ncell[j])))
pd.DataFrame(rows).to_csv(RES / "hao_celltype.tsv", sep="\t", index=False, float_format="%.6g")

okc = (cell_ct >= 0) & (cell_d >= 0)
dn = np.bincount(cell_ct[okc] * ND + cell_d[okc], minlength=C * ND)
dlib = np.bincount(cell_ct[okc] * ND + cell_d[okc], weights=lib[okc], minlength=C * ND)
rows = []
for k, g in enumerate(goi):
    for j, c in enumerate(cts):
        for d, i in dix.items():
            q = j * ND + i
            kk = (k * C + j) * ND + i
            if dn[q] == 0:
                continue
            rows.append(dict(gene=g, celltype=c, donor=d, n_cells=int(dn[q]), cpm=float(dsum[kk] / dlib[q] * 1e6),
                             frac_detected=float(ddet[kk] / dn[q])))
pd.DataFrame(rows).to_csv(RES / "hao_donor.tsv", sep="\t", index=False, float_format="%.6g")
log("pDC IL18R1 CPM", round(float(cpm.at["IL18R1", "pDC"]), 2), "rank", round(float(r.at["IL18R1", "pDC"]), 3),
    "detected", round(float(frac.at["IL18R1", "pDC"]), 3), "n", int(ncell[cti["pDC"]]))
