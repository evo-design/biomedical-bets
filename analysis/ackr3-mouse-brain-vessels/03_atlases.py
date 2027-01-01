"""ACKR3 in brain vascular cells of independent single-cell and single-nucleus datasets (CELLxGENE Discover, raw counts).

Datasets: primary motor cortex non-neuronal nuclei of human, marmoset, and mouse from one study (Bakken et al. 2021),
vascular nuclei of the Human Brain Cell Atlas (Siletti et al. 2023), vascular-enriched nuclei of dorsolateral
prefrontal cortex from donors without neurological disease (Reid et al. 2025), and Tabula Muris Senis brain
non-myeloid cells (2020). Cells are grouped by the authors' cell type labels into endothelial cells, pericytes, smooth
muscle cells, and other classes; each class is pooled into one pseudobulk profile (counts per million, CPM), and
profiles of single donors with at least 10 cells are reported as well.

Species contrasts: for each human (or marmoset) and mouse pair, log2((human + 1) / (mouse + 1)) over one-to-one
orthologs expressed at 10 CPM or more in either species; the background is the fraction of those orthologs whose
ratio is at least as extreme in the same direction as ACKR3.

    python3 analysis/ackr3-mouse-brain-vessels/03_atlases.py
"""
import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from common import GENE, GENES, IN, background, log, one_to_one_orthologs, write

DATASETS = {  # name: (file, use raw counts in .raw, row filter, species)
    "M1_human": ("m1_human", False, None, "human"),
    "M1_marmoset": ("m1_marmoset", False, None, "marmoset"),
    "M1_mouse": ("m1_mouse", False, None, "mouse"),
    "HBCA": ("hbca_vascular", False, None, "human"),
    "DLPFC": ("dlpfc_vascular", True, "normal", "human"),
    "TMS": ("tms_brain_nonmyeloid", True, None, "mouse"),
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
        return "fibro_VLMC"
    if c == "astrocyte" or "bergmann" in c:
        return "astro"
    if "microglia" in c or "macrophage" in c:
        return "myeloid"
    if c == "oligodendrocyte":
        return "oligo"
    if "precursor" in c:
        return "OPC"
    if "neuron" in c:
        return "neuron"
    return "other"


def load(fname, use_raw, disease):
    a = ad.read_h5ad(IN / "cellxgene" / f"{fname}.h5ad")
    if disease is not None:
        a = a[(a.obs["disease"].astype(str) == disease).values].copy()
    X, var = (a.raw.X, a.raw.var) if (use_raw and a.raw is not None) else (a.X, a.var)
    X = sp.csr_matrix(X)
    samp = X.data[:200000]
    if samp.size and np.any(np.abs(samp - np.round(samp)) > 1e-6):
        raise ValueError(f"{fname}: selected matrix is not raw integer counts")
    sym = var["feature_name"].astype(str).values if "feature_name" in var.columns else var.index.astype(str).values
    return a.obs.copy(), X, pd.Index([s.upper() for s in sym])


def pooled(X, m, sym):
    s = np.asarray(X[m].sum(axis=0)).ravel()
    det = np.asarray((X[m] > 0).sum(axis=0)).ravel()
    tot = float(X[m].sum())
    cpm = pd.Series(s / tot * 1e6 if tot > 0 else s * 0.0, index=sym).groupby(level=0).sum()
    pct = pd.Series(det / max(int(m.sum()), 1) * 100, index=sym).groupby(level=0).max()
    return cpm, pct


rows, drows, srows, genewide = [], [], [], {}
for name, (fname, use_raw, disease, species) in DATASETS.items():
    obs, X, sym = load(fname, use_raw, disease)
    cls = np.array([classify(c) for c in obs["cell_type"].astype(str)])
    log(name, X.shape, pd.Series(cls).value_counts().to_dict())
    for k in sorted(set(cls)):
        m = cls == k
        cpm, pct = pooled(X, m, sym)
        genewide[(name, k)] = cpm
        for g in GENES:
            rows.append(dict(dataset=name, species=species, cls=k, n_cells=int(m.sum()),
                             n_donors=int(obs.loc[m, "donor_id"].nunique()), gene=g, cpm=float(cpm.get(g, np.nan)),
                             pct_cells=float(pct.get(g, np.nan))))
        if k not in ("EC", "pericyte", "SMC"):
            continue
        donors = obs["donor_id"].astype(str).values
        stages = obs["development_stage"].astype(str).values
        for d in sorted(set(donors[m])):
            md = m & (donors == d)
            srows.append(dict(dataset=name, species=species, cls=k, donor_index=sorted(set(donors[m])).index(d) + 1,
                              donor_id=d,  # CELLxGENE donor_id, to find donors shared between datasets
                              n_cells=int(md.sum()), development_stage="; ".join(sorted(set(stages[md])))))
            if md.sum() < 10:
                continue
            cpm_d, pct_d = pooled(X, md, sym)
            drows.append(dict(dataset=name, species=species, cls=k, donor_index=sorted(set(donors[m])).index(d) + 1,
                              n_cells=int(md.sum()), cpm=float(cpm_d.get(GENE, np.nan)),
                              pct_cells=float(pct_d.get(GENE, np.nan))))
write(pd.DataFrame(rows).sort_values(["dataset", "cls", "gene"]), "atlas_pooled.tsv")
write(pd.DataFrame(drows).sort_values(["dataset", "cls", "donor_index"]), "atlas_donor_ackr3.tsv")
# CELLxGENE development stage of every donor (all donors, including those with fewer than 10 cells)
write(pd.DataFrame(srows).sort_values(["dataset", "cls", "donor_index"]), "atlas_donor_stages.tsv")

# ---- species contrasts with background over one-to-one orthologs ----
orth = one_to_one_orthologs()
cons, keep = [], {}
pairs = [(h, m) for h in ("M1_human", "HBCA", "DLPFC") for m in ("M1_mouse", "TMS")] + [("M1_marmoset", "M1_mouse")]
for hname, mname in pairs:
    for cls in ("EC", "pericyte", "SMC"):
        if (hname, cls) not in genewide or (mname, cls) not in genewide:
            continue
        bg, expr = background(genewide[(hname, cls)], genewide[(mname, cls)], orth, [GENE])
        bg.insert(0, "cls", cls)
        bg.insert(0, "mouse_dataset", mname)
        bg.insert(0, "human_dataset", hname)
        cons.append(bg)
        if hname == "HBCA" and mname == "M1_mouse" and cls in ("EC", "pericyte"):
            keep[cls] = expr
C = pd.concat(cons, ignore_index=True)
write(C, "atlas_contrasts.tsv")
log(C.to_string())
for cls, expr in keep.items():
    write(expr[["H", "h", "m", "l2"]].sort_values("H").rename(
        columns={"H": "gene", "h": "human_cpm", "m": "mouse_cpm", "l2": "log2_ratio"}),
        f"atlas_background_hbca_m1mouse_{cls}.tsv")
