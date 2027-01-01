"""Per-sample pseudobulk of two fly brain datasets.

1. Aging Fly Cell Atlas (AFCA; GEO GSE218661, head nuclei). GEO provides log-normalized values; counts are recovered
   as expm1(value) scaled so that each nucleus sums to its total_counts, then rounded. Nuclei are summed per sample
   (dataset x sex x age x replicate) for three cell groups: glial cells and CNS neurons (broad annotation) and
   ensheathing glia (fine annotation).
2. Davie et al. 2018 (GEO GSE107451, 57,000-cell whole-brain 10x data, raw UMI). Clusters (res.2) are called glia
   (repo high, elav below the median) or neuron (elav at or above the median, repo below 0.2) from mean marker
   expression, and cells are summed per library (age x genotype x replicate x sex).
Input:  DATA/<slug>/geo/GSE218661_adata_head_S_v1.0.h5ad.gz (decompressed to fly/adata_head.h5ad if missing),
        GSE107451_..._57k_..._MEX.mtx.tsv.tar.gz, GSE107451_..._57k_Metadata.tsv.gz
Output: DATA/<slug>/fly/pb_afca_head.npz, pb_davie.npz"""
import gzip
import shutil
import tarfile

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from common import D

G = D / "geo"
OUT = D / "fly"
OUT.mkdir(exist_ok=True)
AFCA_KEYS = [("afca_annotation_broad", "glial cell"), ("afca_annotation_broad", "CNS neuron"),
             ("afca_annotation", "ensheathing glial cell")]


def save(path, res, **extra):
    np.savez_compressed(path, keys=np.array(list(res.keys())), **extra,
                        **{f"k{i}_samples": v[0] for i, v in enumerate(res.values())},
                        **{f"k{i}_pb": v[1] for i, v in enumerate(res.values())},
                        **{f"k{i}_ncell": v[2] for i, v in enumerate(res.values())})


def sum_by(labels, X):
    us = np.unique(labels)
    M = sp.csr_matrix((np.ones(len(labels)), (pd.Index(us).get_indexer(labels), np.arange(len(labels)))),
                      shape=(len(us), len(labels)))
    return us, (M @ X).toarray().astype(np.float32), np.asarray(M.sum(1)).ravel()


# 1. AFCA head
h5 = OUT / "adata_head.h5ad"
if not h5.exists():
    with gzip.open(G / "GSE218661_adata_head_S_v1.0.h5ad.gz", "rb") as fi, open(str(h5) + ".part", "wb") as fo:
        shutil.copyfileobj(fi, fo, 1 << 24)
    (OUT / "adata_head.h5ad.part").rename(h5)
a = ad.read_h5ad(h5)
X = a.X.tocsr() if sp.issparse(a.X) else sp.csr_matrix(a.X)
E = X.copy()
E.data = np.expm1(E.data)
rs = np.asarray(E.sum(1)).ravel()
C = sp.diags(a.obs.total_counts.values.astype(float) / rs) @ E
C.data = np.round(C.data)
C = C.tocsr()
obs = a.obs.copy()
obs["rep"] = [n.split("_")[-1] for n in obs.index]
obs["sample"] = (obs["dataset"].astype(str) + "_" + obs["sex"].astype(str) + "_" + obs["age"].astype(str) + "_"
                 + obs["rep"])
res = {}
for level, ct in AFCA_KEYS:
    idx = np.where((obs[level].astype(str) == ct).values)[0]
    res[f"head|{level}|{ct}"] = sum_by(obs["sample"].values[idx], C[idx])
    print("AFCA", ct, "nuclei", len(idx), "samples", len(res[f"head|{level}|{ct}"][0]), flush=True)
save(OUT / "pb_afca_head.npz", res, genes=np.array(a.var_names))
del a, X, E, C

# 2. Davie
with tarfile.open(G / "GSE107451_DGRP-551_w1118_WholeBrain_57k_0d_1d_3d_6d_9d_15d_30d_50d_10X_DGEM_MEX.mtx.tsv.tar.gz") as t:
    names = {m.name: m for m in t.getmembers()}
    genes = pd.read_csv(t.extractfile(names["./genes.tsv"]), sep="\t", header=None)
    bc = pd.read_csv(t.extractfile(names["./barcodes.tsv"]), sep="\t", header=None)[0].values
    mtx = pd.read_csv(t.extractfile(names["./matrix.mtx"]), sep=" ", comment="%", header=None)
shape = mtx.iloc[0].values
mtx = mtx.iloc[1:]
X = sp.csr_matrix((mtx[2].values.astype(np.float32), (mtx[1].values - 1, mtx[0].values - 1)),
                  shape=(int(shape[1]), int(shape[0])))
meta = pd.read_csv(G / "GSE107451_DGRP-551_w1118_WholeBrain_57k_Metadata.tsv.gz", sep="\t")
meta = meta.loc[:, ~meta.columns.duplicated()]
m = meta.set_index("new_barcode")
sel = np.array([b in m.index for b in bc])
if sel.sum() < 0.9 * len(bc):
    raise RuntimeError(f"Davie barcode alignment failed: {sel.sum()} of {len(bc)}")
X, bc = X[sel], bc[sel]
m = m.loc[bc]
sym = genes[1].values
gi = {s: i for i, s in enumerate(sym)}
cpm = sp.diags(1e4 / np.maximum(np.asarray(X.sum(1)).ravel(), 1)) @ X


def mk(g):
    return np.asarray(cpm[:, gi[g]].todense()).ravel() if g in gi else np.zeros(X.shape[0])


cl = m["res.2"].astype(str).values
cs = pd.DataFrame({g: mk(g) for g in ["repo", "elav"]})
cs["cl"] = cl
cm = cs.groupby("cl").mean()
glia_cl = cm.index[(cm.repo > 0.5) & (cm.elav < cm.elav.median())]
neur_cl = cm.index[(cm.elav >= cm.elav.median()) & (cm.repo < 0.2)]
print("Davie glia clusters", list(glia_cl), "neuron clusters", len(neur_cl), flush=True)
cls = np.full(len(cl), "other", dtype=object)
cls[np.isin(cl, neur_cl)] = "neuron"
cls[np.isin(cl, glia_cl)] = "glia"
lib = (m["Age"].astype(str) + "_" + m["Genotype"].astype(str) + "_" + m["Replicate"].astype(str) + "_"
       + m["sex"].astype(str)).values
res = {}
for name in ["neuron", "glia"]:
    idx = np.where(cls == name)[0]
    res[name] = sum_by(lib[idx], X[idx])
    print("Davie", name, "cells", len(idx), "libraries", len(res[name][0]), flush=True)
save(OUT / "pb_davie.npz", res, genes_fbgn=genes[0].values, genes_sym=sym)
