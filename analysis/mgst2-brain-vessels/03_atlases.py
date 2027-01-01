"""Brain vascular single-nucleus atlases of human, marmoset, and mouse from CELLxGENE Discover (raw counts).

Human: primary motor cortex non-neuronal nuclei (Bakken et al. 2021), Human Brain Cell Atlas vascular nuclei (Siletti
et al. 2023), and dorsolateral prefrontal cortex vascular nuclei from donors without a neurological diagnosis (Neuron
2025). Marmoset and mouse: the primary motor cortex non-neuronal nuclei of the same cross-species study; mouse also
Tabula Muris Senis brain non-myeloid cells (Smart-seq2, whole cells). Nuclei are
grouped by their published cell type into endothelial cells (any type containing "endothelial"), pericytes, and smooth
muscle cells, and pooled into pseudobulk counts per million (CPM) per dataset and per donor. Species are compared over
one-to-one orthologs (MGI) expressed at 10 CPM or more in either species, ranking log2((human + 1) / (mouse + 1)).

    python3 analysis/mgst2-brain-vessels/03_atlases.py
"""
import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from common import GENE, GENES, IN, background, log, one_to_one_orthologs, write

CX = IN / "cellxgene"
DATASETS = {  # name: (file, use .raw, species, keep only donors without a diagnosis)
    "M1_human": ("m1_human.h5ad", False, "human", False),
    "HBCA": ("hbca_vascular.h5ad", False, "human", False),
    "DLPFC": ("dlpfc_vascular.h5ad", True, "human", True),
    "M1_marmoset": ("m1_marmoset.h5ad", False, "marmoset", False),
    "M1_mouse": ("m1_mouse.h5ad", False, "mouse", False),
    "TMS_mouse": ("tms_brain_nonmyeloid.h5ad", True, "mouse", False),
}


def classify(ct):
    c = (ct or "").lower()
    if "endothelial" in c:
        return "EC"
    if "pericyte" in c:
        return "pericyte"
    if "smooth muscle" in c:
        return "SMC"
    if "fibroblast" in c or "leptomeningeal" in c:
        return "fibroblast"
    if "microglia" in c or "macrophage" in c:
        return "myeloid"
    return "other"


rows, genewide = [], {}
for name, (fn, use_raw, species, normal_only) in DATASETS.items():
    a = ad.read_h5ad(CX / fn)
    if normal_only:
        a = a[a.obs["disease"].astype(str) == "normal"].copy()
    X = a.raw.X if (use_raw and a.raw is not None) else a.X
    var = a.raw.var if (use_raw and a.raw is not None) else a.var
    X = sp.csr_matrix(X)
    sym = pd.Index(var["feature_name"].astype(str).str.upper().values)
    samp = X.data[:200000]
    nonint = float(np.mean(np.abs(samp - np.round(samp)) > 1e-6)) if samp.size else 0.0
    obs = a.obs.copy()
    obs["cls"] = [classify(c) for c in obs["cell_type"].astype(str)]
    log(name, X.shape, "non-integer fraction", nonint, obs["cls"].value_counts().to_dict())
    if nonint > 0:
        raise SystemExit(f"{name}: counts are not integers")
    tot = np.asarray(X.sum(1)).ravel()
    for cls in ("EC", "pericyte", "SMC", "fibroblast", "myeloid"):
        m = (obs["cls"] == cls).values
        if m.sum() == 0:
            continue
        s = np.asarray(X[m].sum(0)).ravel()
        det = np.asarray((X[m] > 0).sum(0)).ravel()
        cpm = pd.Series(s / tot[m].sum() * 1e6, index=sym).groupby(level=0).sum()
        pct = pd.Series(det / m.sum() * 100, index=sym).groupby(level=0).max()
        genewide[(name, cls)] = cpm
        for g in GENES:
            rows.append(dict(dataset=name, species=species, cls=cls, donor="all", n_cells=int(m.sum()),
                             n_donors=int(obs.loc[m, "donor_id"].nunique()), gene=g,
                             cpm=float(cpm.get(g, np.nan)), pct_cells=float(pct.get(g, np.nan)), in_features=g in cpm.index))
        for d in sorted(obs.loc[m, "donor_id"].astype(str).unique()):
            md = m & (obs["donor_id"].astype(str) == d).values
            if md.sum() < 10:
                continue
            sd = np.asarray(X[md].sum(0)).ravel()
            cd = pd.Series(sd / tot[md].sum() * 1e6, index=sym).groupby(level=0).sum()
            for g in GENES:
                rows.append(dict(dataset=name, species=species, cls=cls, donor=d, n_cells=int(md.sum()), n_donors=1,
                                 gene=g, cpm=float(cd.get(g, np.nan)), pct_cells=np.nan, in_features=g in cd.index))
write(pd.DataFrame(rows), "atlas_cpm.tsv")

# ---- species contrasts with genome-wide background ----
orth = one_to_one_orthologs()
cons = []
for mname in ("M1_mouse", "TMS_mouse"):
    for hname in ("M1_human", "HBCA", "DLPFC", "M1_marmoset"):
        for cls in ("EC", "pericyte", "SMC"):
            if (hname, cls) in genewide and (mname, cls) in genewide:
                bg, _ = background(genewide[(hname, cls)], genewide[(mname, cls)], orth, [GENE, "MGST3", "LTC4S", "MGST1", "CLDN5"])
                bg.insert(0, "cls", cls)
                bg.insert(0, "contrast", f"{hname}_vs_{mname}")
                cons.append(bg)
write(pd.concat(cons, ignore_index=True), "atlas_contrasts.tsv")
