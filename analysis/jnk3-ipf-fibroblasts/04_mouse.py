"""Mapk10 in mouse lung fibroblasts, untreated and after bleomycin, with a detection control in mouse neurons.

Datasets: Tabula Muris Senis lung (10x 3' and Smart-seq2; raw counts from .raw), mouse motor cortex CGE-derived
interneurons (counts in X; only the 10x 3' v2 cells, since the dataset also holds Patch-seq cells), and Tsukui et al. 2020 Col1a1-GFP+ sorted lung cells (two bleomycin-treated
and two untreated mice; cells with at least 1,000 UMIs; fibroblasts = Pdgfra > 0, Ptprc = 0, Pecam1 = 0; alveolar
fibroblasts additionally Npnt > 0 and Pi16 = 0).

Writes results/mouse_mapk10.tsv and results/tsukui_samples.tsv.
"""
import anndata as ad
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

from common import DL, MIN_UMIS, MOP_CGE, RES, TMS_10X, TMS_SS2

GENES = ["Mapk10", "Col1a1"]
rows = []
for name, path, assay, groups in [
        ("TMS_lung_10x", TMS_10X, None, {"fibroblasts": ["fibroblast of lung", "pulmonary interstitial fibroblast"],
                                         "fibroblast of lung": ["fibroblast of lung"]}),
        ("TMS_lung_SmartSeq2", TMS_SS2, None, {"fibroblasts": ["fibroblast of lung", "pulmonary interstitial fibroblast"],
                                               "fibroblast of lung": ["fibroblast of lung"]}),
        # the interneuron dataset also holds Patch-seq cells; keep only the 10x cells
        ("MOp_CGE_interneurons_10x", MOP_CGE, "10x 3' v2", {"GABAergic neuron": ["GABAergic neuron"]})]:
    a = ad.read_h5ad(path)
    if assay is not None:
        keep = (a.obs["assay"].astype(str) == assay).values
        print(name, "cells by assay:", a.obs["assay"].astype(str).value_counts().to_dict(), flush=True)
        a = a[keep].copy()
    X = a.raw.X if a.raw is not None else a.X
    var = a.raw.var if a.raw is not None else a.var
    sym = var["feature_name"].astype(str).values
    X = sp.csr_matrix(X)
    nonint = np.abs(X.data - np.round(X.data)).max() if X.nnz else 0.0
    assert nonint < 1e-6, f"{name}: matrix is not integer counts"
    idx = {s: k for k, s in enumerate(sym)}
    lib = np.asarray(X.sum(1)).ravel()
    M = {g: np.asarray(X[:, idx[g]].todense()).ravel() for g in GENES}
    ct = a.obs["cell_type"].astype(str).values
    print(name, a.shape, "raw" if a.raw is not None else "X", "max Mapk10 count", M["Mapk10"].max(), flush=True)
    for gname, cts in groups.items():
        m = np.isin(ct, cts)
        rows.append(dict(dataset=name, group=gname, n=int(m.sum()),
                         mapk10_cpm=M["Mapk10"][m].sum() / lib[m].sum() * 1e6,
                         detect=(M["Mapk10"][m] > 0).mean(),
                         col1a1_cpm=M["Col1a1"][m].sum() / lib[m].sum() * 1e6,
                         max_mapk10_count_dataset=M["Mapk10"].max()))
R = pd.DataFrame(rows)
R.to_csv(RES / "mouse_mapk10.tsv", sep="\t", index=False, float_format="%.6g")
print(R.round(4).to_string(), flush=True)

# ---- Tsukui et al. 2020 GSE132771, Col1a1-GFP+ cells
T = DL / "tsukui"
out = []
for s in ["GSM3891612_Bleo1_GFPp", "GSM3891613_Bleo2_GFPp", "GSM3891616_UT1_GFPp", "GSM3891617_UT2_GFPp"]:
    m = scipy.io.mmread(T / f"{s}_matrix.mtx.gz").tocsr()
    genes = pd.read_csv(T / f"{s}_genes.tsv.gz", sep="\t", header=None)[1].astype(str).values
    lib = np.asarray(m.sum(0)).ravel()
    ok = lib >= MIN_UMIS
    gi = {}
    for i, x in enumerate(genes):
        gi.setdefault(x, i)

    def v(x):
        return np.asarray(m[gi[x], :].todense()).ravel()[ok]
    L = lib[ok]
    fib = (v("Pdgfra") > 0) & (v("Ptprc") == 0) & (v("Pecam1") == 0)
    alv = fib & (v("Npnt") > 0) & (v("Pi16") == 0)
    r = dict(sample=s, group="bleomycin" if "Bleo" in s else "untreated", n_cells=int(ok.sum()),
             n_fib=int(fib.sum()), n_alvfib=int(alv.sum()))
    for lab, msk in [("fib", fib), ("alvfib", alv)]:
        for gname in ["Mapk10", "Col1a1", "Cthrc1"]:
            r[f"{lab}_{gname}_cpm"] = v(gname)[msk].sum() / L[msk].sum() * 1e6
        r[f"{lab}_Mapk10_detect"] = (v("Mapk10")[msk] > 0).mean()
    out.append(r)
S = pd.DataFrame(out)
S.to_csv(RES / "tsukui_samples.tsv", sep="\t", index=False, float_format="%.6g")
print(S.round(3).T.to_string())
