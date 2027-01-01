"""F10 in macrophages, monocytes, fibroblasts, and tumor cells of three kidney cancers (GEO GSE152938, 10x).

Samples: one papillary renal cell carcinoma (pRCC) and two clear-cell carcinomas (ccRCC1, ccRCC2). Per sample, cells
with at least 200 detected genes and under 25% mitochondrial reads are kept; counts are normalized to 10,000 per cell
and log-transformed; 2,000 variable genes, 30 principal components, and k-means clustering (k = 30, fixed seed)
follow. Each cluster takes the cell class whose marker-set score (scanpy score_genes) is highest on average. A second,
cluster-free gate takes cells with CD68, PTPRC, and C1QA or CD163 reads and no COL1A2 read. A cell is F10-positive with
at least one raw read. Writes results/rcc_classes.tsv (sample by class, plus the gate and all cells) and
results/rcc_clusters.tsv (every cluster with its class and marker detection).
"""
import gzip
import io
import os
import tarfile

import numpy as np
import pandas as pd
import scipy.io

os.environ.setdefault("OMP_NUM_THREADS", "1")
import anndata as ad  # noqa: E402
import scanpy as sc  # noqa: E402
from sklearn.cluster import KMeans  # noqa: E402

from common import IN, RES, log  # noqa: E402

SAMPLES = ["GSM4630027_pRCC", "GSM4630028_ccRCC1", "GSM4630029_ccRCC2"]
MARK = {"macrophage": ["CD68", "CD163", "C1QA", "C1QB", "APOE", "MS4A7"],
        "monocyte": ["CD14", "FCN1", "S100A8", "S100A9", "VCAN", "LYZ"],
        "T/NK": ["CD3E", "CD3D", "NKG7", "GNLY", "CD2"],
        "B/plasma": ["MS4A1", "CD79A", "JCHAIN", "MZB1"],
        "fibroblast": ["COL1A1", "COL1A2", "DCN", "LUM", "COL3A1"],
        "pericyte/SMC": ["RGS5", "PDGFRB", "ACTA2", "MYH11", "NOTCH3"],
        "endothelial": ["PECAM1", "VWF", "CDH5", "KDR", "PLVAP"],
        "epithelial/tumor": ["EPCAM", "KRT8", "KRT18", "CA9", "PAX8", "CDH16"],
        "mast": ["TPSAB1", "CPA3", "KIT"]}
SHOW = ["F10", "CD68", "CD163", "C1QA", "CD14", "PTPRC", "COL1A2", "DCN", "LUM", "RGS5", "PDGFRB", "EPCAM", "CA9",
        "PAX8"]
K, SEED = 30, 0


def load(s):
    with tarfile.open(IN / "rcc" / f"{s}.tar.gz") as tar:
        get = {m.name: m for m in tar.getmembers()}
        rd = {n: io.BytesIO(tar.extractfile(get[n]).read()) for n in ("matrix.mtx.gz", "features.tsv.gz",
                                                                     "barcodes.tsv.gz")}
    X = scipy.io.mmread(gzip.GzipFile(fileobj=rd["matrix.mtx.gz"])).T.tocsr().astype(np.float32)
    feat = pd.read_csv(rd["features.tsv.gz"], sep="\t", header=None, compression="gzip")
    bcs = pd.read_csv(rd["barcodes.tsv.gz"], sep="\t", header=None, compression="gzip")[0].astype(str)
    feat = feat[feat[2] == "Gene Expression"] if feat.shape[1] > 2 else feat
    if X.shape[1] != len(feat):
        raise SystemExit(f"{s}: matrix has {X.shape[1]} genes, features file {len(feat)}")
    a = ad.AnnData(X=X, obs=pd.DataFrame(index=bcs.values), var=pd.DataFrame({"gene_ids": feat[0].values},
                                                                              index=feat[1].astype(str).values))
    a.var_names_make_unique()
    return a


cls_rows, cl_rows = [], []
for s in SAMPLES:
    a = load(s)
    n0 = a.n_obs
    sc.pp.filter_cells(a, min_genes=200)
    a.var["mt"] = a.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], inplace=True)
    a = a[a.obs.pct_counts_mt < 25].copy()
    log(s, "cells kept", a.n_obs, "of", n0)
    cnt = a.X.copy()
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    sc.pp.highly_variable_genes(a, n_top_genes=2000)
    sc.pp.pca(a, n_comps=30, mask_var="highly_variable")
    a.obs["cl"] = KMeans(n_clusters=K, n_init=5, random_state=SEED).fit_predict(a.obsm["X_pca"])
    for k, gl in MARK.items():
        sc.tl.score_genes(a, [g for g in gl if g in a.var_names], score_name="s_" + k)
    mean = a.obs.groupby("cl")[["s_" + k for k in MARK]].mean()
    lab = mean.idxmax(axis=1).str[2:]
    a.obs["cls"] = a.obs["cl"].map(lab)
    P = {g: (np.asarray(cnt[:, a.var_names.get_loc(g)].todense()).ravel() >= 1) for g in SHOW}
    name = s.split("_", 1)[1]
    for c, ix in a.obs.groupby("cls").indices.items():
        cls_rows.append({"sample": name, "class": c, "n_cells": len(ix)} | {f"n_{g}": int(P[g][ix].sum()) for g in SHOW})
    gate = P["CD68"] & (P["C1QA"] | P["CD163"]) & P["PTPRC"] & ~P["COL1A2"]
    cls_rows.append({"sample": name, "class": "gate: CD68+ PTPRC+ (C1QA or CD163)+ COL1A2-", "n_cells": int(gate.sum())}
                    | {f"n_{g}": int(P[g][gate].sum()) for g in SHOW})
    cls_rows.append({"sample": name, "class": "all cells", "n_cells": a.n_obs} | {f"n_{g}": int(P[g].sum()) for g in SHOW})
    for c, ix in a.obs.groupby("cl").indices.items():
        cl_rows.append({"sample": name, "cluster": int(c), "class": lab[c], "n_cells": len(ix)}
                       | {f"F_{g}": float(P[g][ix].mean()) for g in SHOW})

C = pd.DataFrame(cls_rows)
C.to_csv(RES / "rcc_classes.tsv", sep="\t", index=False)
pd.DataFrame(cl_rows).sort_values(["sample", "cluster"]).to_csv(RES / "rcc_clusters.tsv", sep="\t", index=False,
                                                               float_format="%.6g")
log(C.assign(F10=lambda d: (d.n_F10 / d.n_cells).round(4))[["sample", "class", "n_cells", "F10"]].to_string())
