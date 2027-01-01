"""CCL24 in liver macrophages of humans and mice from one laboratory and platform (Ramachandran et al. 2019, GSE136103).

Human: healthy and cirrhotic liver, CD45+ and CD45- fractions (blood samples are not used). Mouse: healthy and
CCl4-fibrotic liver myeloid cells. Per species, cells with at least 500 detected genes and at most 20% mitochondrial
reads are kept; counts are normalized to 10,000 per cell and log-transformed; 2,000 variable genes (per-sample
batches), scaling, 30 principal components, and k-means clustering (k = 30, fixed seed) follow. Each cluster gets the
cell class whose marker set it expresses best (mean share of cells with each marker, at least 0.3, else unassigned).
Kupffer-like clusters are macrophage clusters in which at least 80% of cells carry CD5L (human) or Clec4f (mouse).
Writes results/ramach_<species>_clusters.tsv, _classes.tsv (condition by class), and _samples.tsv (sample by class).
"""
import gzip
import io
import os
import re
import tarfile

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

os.environ.setdefault("OMP_NUM_THREADS", "1")
import anndata as ad  # noqa: E402
import scanpy as sc  # noqa: E402
from sklearn.cluster import KMeans  # noqa: E402

from common import IN, RES, log  # noqa: E402

MARKERS = {
    "human": {
        "macrophage": ["C1QA", "C1QB", "CD68", "APOE"], "monocyte": ["FCN1", "S100A8", "VCAN", "LYZ"],
        "cDC": ["CD1C", "FCER1A", "CLEC10A", "CLEC9A"], "T_NK": ["CD3E", "NKG7", "GZMA", "CD2"],
        "B_plasma": ["CD79A", "MS4A1", "JCHAIN", "MZB1"], "mast": ["TPSAB1", "CPA3", "KIT", "MS4A2"],
        "neutrophil": ["CSF3R", "FCGR3B", "CXCR2", "S100A9"], "endothelial": ["PECAM1", "CDH5", "CLDN5", "VWF"],
        "mesenchymal": ["DCN", "LUM", "COL1A2", "PDGFRB"], "hepatocyte": ["ALB", "APOA1", "TF", "HP"],
        "cholangiocyte": ["EPCAM", "KRT7", "KRT19", "SOX9"],
    },
    "mouse": {
        "macrophage": ["C1qa", "C1qb", "Cd68", "Adgre1"], "monocyte": ["Ly6c2", "Plac8", "Ccr2", "Chil3"],
        "cDC": ["Cd209a", "Flt3", "Xcr1", "H2-Ab1"], "T_NK": ["Cd3e", "Nkg7", "Gzma", "Cd2"],
        "B_plasma": ["Cd79a", "Ms4a1", "Jchain", "Mzb1"], "neutrophil": ["S100a8", "S100a9", "Retnlg", "Csf3r"],
        "endothelial": ["Pecam1", "Cdh5", "Cldn5", "Kdr"], "mesenchymal": ["Dcn", "Lum", "Col1a2", "Pdgfrb"],
        "hepatocyte": ["Alb", "Apoa1", "Ttr", "Serpina1a"],
    },
}
TARGET = {"human": "CCL24", "mouse": "Ccl24"}
KC = {"human": "CD5L", "mouse": "Clec4f"}
EXTRA = {"human": ["CD5L", "MARCO", "VSIG4", "TIMD4", "PTPRC"], "mouse": ["Clec4f", "Vsig4", "Timd4", "Marco", "Ptprc"]}
K, SEED = 30, 0

tar = tarfile.open(IN / "geo" / "GSE136103_RAW.tar")
members = {m.name: m for m in tar.getmembers()}


def read(name):
    return io.BytesIO(tar.extractfile(members[name]).read())


def samples(species):
    pat = re.compile(r"^(GSM\d+)_(.+)_matrix\.mtx\.gz$")
    out = []
    for n in sorted(members):
        m = pat.match(n)
        if not m:
            continue
        s = m.group(2)
        if species == "human" and (s.startswith("healthy") or s.startswith("cirrhotic")):
            out.append((m.group(1), s, s.split("_")[0].rstrip("0123456789")))
        if species == "mouse" and s.startswith("mouse_"):
            out.append((m.group(1), s, s.split("_")[1]))
    return out


def load(gsm, s):
    X = scipy.io.mmread(gzip.GzipFile(fileobj=read(f"{gsm}_{s}_matrix.mtx.gz"))).T.tocsr().astype(np.float32)
    genes = pd.read_csv(read(f"{gsm}_{s}_genes.tsv.gz"), sep="\t", header=None, compression="gzip")
    bcs = pd.read_csv(read(f"{gsm}_{s}_barcodes.tsv.gz"), sep="\t", header=None, compression="gzip")[0].astype(str)
    a = ad.AnnData(X=X, obs=pd.DataFrame(index=[f"{s}_{b}" for b in bcs]),
                   var=pd.DataFrame(index=genes[1].astype(str).values))
    a = a[:, ~a.var_names.duplicated()].copy()
    return a


for species in ("mouse", "human"):
    parts = []
    for gsm, s, cond in samples(species):
        a = load(gsm, s)
        mt = a.var_names.str.upper().str.startswith("MT-")
        ng = np.asarray((a.X > 0).sum(1)).ravel()
        tot = np.asarray(a.X.sum(1)).ravel()
        mfrac = np.asarray(a.X[:, mt].sum(1)).ravel() / np.maximum(tot, 1)
        keep = (ng >= 500) & (mfrac <= 0.20)
        a = a[keep].copy()
        a.obs["sample"] = s
        a.obs["condition"] = cond
        parts.append(a)
        log(species, s, cond, "cells kept", int(keep.sum()), "of", len(keep))
    A = ad.concat(parts, join="inner")
    C = A.X.copy().tocsc()
    sc.pp.normalize_total(A, target_sum=1e4)
    sc.pp.log1p(A)
    sc.pp.highly_variable_genes(A, n_top_genes=2000, batch_key="sample")
    B = A[:, A.var["highly_variable"]].copy()
    sc.pp.scale(B, max_value=10)
    sc.tl.pca(B, n_comps=30, svd_solver="arpack", random_state=SEED)
    lab = KMeans(n_clusters=K, random_state=SEED, n_init=10).fit_predict(B.obsm["X_pca"])
    # renumber clusters by size (then by first cell) so that the labels do not depend on k-means internals
    order = pd.Series(lab).value_counts().sort_index().sort_values(ascending=False, kind="stable").index.tolist()
    lab = np.array([order.index(x) for x in lab])
    A.obs["cl"] = lab
    genes = list(dict.fromkeys([TARGET[species]] + [g for gs in MARKERS[species].values() for g in gs]
                               + EXTRA[species]))
    genes = [g for g in genes if g in A.var_names]
    det = pd.DataFrame({g: np.asarray((C[:, A.var_names.get_loc(g)] > 0).todense()).ravel() for g in genes},
                       index=A.obs_names)
    det["cl"], det["sample"], det["condition"] = A.obs["cl"].values, A.obs["sample"].values, A.obs["condition"].values
    rows = []
    for cl, sub in det.groupby("cl"):
        r = {"cl": int(cl), "n_cells": len(sub)}
        for k, gs in MARKERS[species].items():
            r["m_" + k] = float(np.mean([sub[g].mean() for g in gs if g in sub]))
        for g in genes:
            r["F_" + g] = float(sub[g].mean())
        rows.append(r)
    T = pd.DataFrame(rows)
    mcols = [c for c in T.columns if c.startswith("m_")]
    best = T[mcols].idxmax(axis=1).str[2:]
    T["class"] = np.where(T[mcols].max(axis=1) >= 0.3, best, "unassigned")
    kc = (T["class"] == "macrophage") & (T["F_" + KC[species]] >= 0.8)
    T.loc[kc, "class"] = "Kupffer-like macrophage"
    T.to_csv(RES / f"ramach_{species}_clusters.tsv", sep="\t", index=False, float_format="%.6g")
    det["class"] = det["cl"].map(dict(zip(T.cl, T["class"])))
    tg = TARGET[species]
    g1 = det.groupby(["condition", "class"]).agg(n_cells=(tg, "size"), n_ccl24=(tg, "sum"),
                                                 n_kc_marker=(KC[species], "sum")).reset_index()
    g1.to_csv(RES / f"ramach_{species}_classes.tsv", sep="\t", index=False)
    g2 = det.groupby(["sample", "class"]).agg(n_cells=(tg, "size"), n_ccl24=(tg, "sum")).reset_index()
    g2.to_csv(RES / f"ramach_{species}_samples.tsv", sep="\t", index=False)
    log(g1.assign(F=lambda d: (d.n_ccl24 / d.n_cells).round(4)).to_string())
